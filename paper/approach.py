"""How well does each stage of the approach work? Numbers for the preprint, from the data we already have.

    python paper/approach.py      # -> data/paper/approach_*.csv and the numbers printed for paper/approach.md

A1  Stage counts: PDB sweep -> first shells -> graphene arrangements -> xTB -> DFT.
A2  Coverage: how many of the 96 N/S/O/C arrangements (20 single, 76 double vacancy) the PDB holds per metal.
A3  Mapping fidelity: the relaxed graphene site against the enzyme shell it came from (data/geometry_mismatch.csv).
A4  The xTB stage as a filter, prospectively: DFT hit rate of the sites xTB picked (batch 3, predictions recorded
    in data/xtb_selected.csv before the runs) against the sites picked from enzyme knowledge alone (batches 1 and 2),
    and the recorded predictions against the DFT outcome.
A5  The xTB stage on every xTB/DFT pair with leave-one-out offsets: rank correlation, AUC and precision.
A6  Compute: core-hours of xTB and DFT, and per DFT hit.
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(DATA, "paper")
sys.path.insert(0, os.path.join(ROOT, "screen"))
sys.path.insert(0, os.path.join(ROOT, "paper"))
import xtb_scan as xs                    # noqa: E402
from calibrate import canonical          # noqa: E402
from open_questions import environments_by_metal   # noqa: E402

HITS = [0.2, 0.3]       # eV, |dG_H| counted as a hit (0.3: the selection window of batch 3)


def wilson(k, n, z=1.96):
    """95 % Wilson interval of a proportion."""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def a1_counts():
    s = pd.read_parquet(os.path.join(DATA, "complete", "sites.parquet"),
                        columns=["entry_id", "metal", "is_representative", "preferred_site", "reaction"])
    rep = s[s.is_representative]
    bio = rep[rep.metal.isin(xs.METALS)]
    env = environments_by_metal()
    x = pd.read_csv(os.path.join(DATA, "xtb_scan.csv"))
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    st = pd.read_csv(os.path.join(DATA, "stability_graphene.csv"))
    rows = [("PDB entries with a d-block metal site", s.entry_id.nunique()),
            ("metal sites", len(s)),
            ("representative sites (one copy per chemically equivalent group)", len(rep)),
            ("... of the nine enzyme metals (V Mn Fe Co Ni Cu Zn Mo W)", len(bio)),
            ("... that map onto a single or double vacancy", int(bio.preferred_site.isin(["SV", "DV"]).sum())),
            ("... of them in the enzymes of the four reactions (EC search)", int(bio.reaction.fillna("").ne("").sum())),
            ("distinct metal + N/S/O/C arrangements in the PDB (>= 1 entry)", sum(1 for n in env.values() if n >= 1)),
            ("... with >= 5 entries", sum(1 for n in env.values() if n >= 5)),
            ("xTB sites (scan + library)", x.motif.nunique()),
            ("xTB sites from enzyme environments (scan)", x[x.source == "scan"].motif.nunique()),
            ("xTB sites of the systematic library", x[x.source == "library"].motif.nunique()),
            ("DFT sites with dG_H", d.dropna(subset=["dG_H"]).motif.nunique()),
            ("DFT sites with formation energy and dissolution potential", st.dropna(subset=["E_f"]).motif.nunique())]
    out = pd.DataFrame(rows, columns=["stage", "count"])
    out.to_csv(os.path.join(OUT, "approach_counts.csv"), index=False)
    return out


def a2_coverage():
    env = environments_by_metal()
    space = {xs.arrangement(m)[1:] for m in xs.library_motifs() if m.startswith("Fe-")}
    rows = []
    for metal in xs.METALS:
        seen1 = {a[1:] for a, n in env.items() if a[0] == metal and n >= 1}
        seen5 = {a[1:] for a, n in env.items() if a[0] == metal and n >= 5}
        rows.append({"metal": metal, "arrangements": len(space), "in_pdb": len(seen1 & space),
                     "in_pdb_5": len(seen5 & space),
                     "SV_in_pdb": sum(1 for a in seen1 & space if a[0] == "SV"),
                     "DV_in_pdb": sum(1 for a in seen1 & space if a[0] == "DV")})
    any1 = {a[1:] for a, n in env.items() if n >= 1} & space
    any5 = {a[1:] for a, n in env.items() if n >= 5} & space
    rows.append({"metal": "any", "arrangements": len(space), "in_pdb": len(any1), "in_pdb_5": len(any5),
                 "SV_in_pdb": sum(1 for a in any1 if a[0] == "SV"), "DV_in_pdb": sum(1 for a in any1 if a[0] == "DV")})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "approach_coverage.csv"), index=False)
    return out


def a3_mapping():
    g = pd.read_csv(os.path.join(DATA, "geometry_mismatch.csv"))
    rows = []
    for (model, site), h in list(g.groupby(["model", "site"])) + [(("all", "all"), g)]:
        row = {"model": model, "site": site, "motifs": len(h), "all_donors_kept": (h.donors_lost == 0).mean(),
               "angle_rms_median": h.angle_rms.median(), "h_enzyme_median": h.h_enzyme.median(),
               "h_model_median": h.h_model.median()}
        for el in "NOSC":
            e, m = h["d_%s_enzyme" % el], h["d_%s_model" % el]
            row["dd_%s_median" % el] = (m - e).median()
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(OUT, "approach_mapping.csv"), index=False, float_format="%.3f")
    return out


def dft_sites():
    """One row per DFT site and H position, with the batch it was picked in."""
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv")).dropna(subset=["dG_H"])
    d["batch"] = d.enzyme.str.extract(r"^(xTB scan|xTB library|xTB calibration anchor|xTB random sample|benchmark)")[0]
    d["batch"] = d.batch.fillna("enzyme knowledge").replace({"xTB scan": "xTB-picked (batch 3)",
                                                              "xTB library": "xTB-picked (library)",
                                                              "benchmark": "enzyme knowledge"})
    raw = d.enzyme.str.contains(": raw dG_H", regex=False, na=False)     # metals without a DFT offset yet
    d.loc[d.batch.eq("xTB-picked (library)"), "batch"] = np.where(raw[d.batch.eq("xTB-picked (library)")],
                                                                   "xTB-picked (library, raw)",
                                                                   "xTB-picked (library, calibrated)")
    return d


def a4_prospective():
    d = dft_sites()
    rows = []
    on_metal = (d.state == "H_M") & (d.H_partner == "M")      # where the H ended, not where it started
    for rule, sub in [("best H position", d), ("H on the metal", d[on_metal])]:
        best = sub.assign(a=sub.dG_H.abs()).sort_values("a").drop_duplicates("motif")
        for batch, g in best.groupby("batch"):
            row = {"rule": rule, "batch": batch, "sites": len(g), "median_abs_dG": g.a.median()}
            for w in HITS:
                k = int((g.a <= w).sum())
                lo, hi = wilson(k, len(g))
                row.update({"hits_%.1f" % w: k, "rate_%.1f" % w: k / len(g), "lo_%.1f" % w: lo, "hi_%.1f" % w: hi})
            rows.append(row)
    rates = pd.DataFrame(rows)
    from scipy.stats import fisher_exact
    tests = []
    for rule in rates.rule.unique():
        r = rates[rates.rule == rule].set_index("batch")
        for other in ["enzyme knowledge", "xTB random sample"]:     # batch 3 against picks without xTB / at random
            if other not in r.index:
                continue
            for w in HITS:
                a, b = r.loc["xTB-picked (batch 3)"], r.loc[other]
                table = [[a["hits_%.1f" % w], a.sites - a["hits_%.1f" % w]],
                         [b["hits_%.1f" % w], b.sites - b["hits_%.1f" % w]]]
                tests.append({"rule": rule, "against": other, "window": w, "odds_ratio": fisher_exact(table)[0],
                              "p_fisher": fisher_exact(table)[1]})
    # the recorded predictions (calibration of the day) against the DFT value of the same site and H position
    sel = pd.read_csv(os.path.join(DATA, "xtb_selected.csv"))
    sel["key"] = sel.motif.map(canonical) + "#" + sel.state
    d["key"] = d.motif.map(canonical) + "#" + d.state
    p = sel.merge(d[["key", "dG_H"]].rename(columns={"dG_H": "dG_H_dft"}), on="key", how="left")
    p["error"] = p.dG_H_dft - p.dG_H_cal
    pred = {"selected": len(p), "with_dft": int(p.dG_H_dft.notna().sum()), "mae": p.error.abs().mean(),
            "median_abs_error": p.error.abs().median(), "mean_error": p.error.mean(),
            "within_0.3_of_prediction": (p.error.abs() <= 0.3).mean()}
    rates.to_csv(os.path.join(OUT, "approach_prospective_rates.csv"), index=False, float_format="%.3f")
    pd.DataFrame(tests).to_csv(os.path.join(OUT, "approach_prospective_tests.csv"), index=False, float_format="%.4f")
    p.to_csv(os.path.join(OUT, "approach_prospective_predictions.csv"), index=False, float_format="%.3f")
    return rates, pd.DataFrame(tests), pred


def a5_loo():
    from scipy.stats import mannwhitneyu, spearmanr
    c = pd.read_csv(os.path.join(DATA, "xtb_calibration.csv"))
    c["metal"] = c.motif_dft.str.split("-").str[0]
    c["key"] = np.where(c.state_dft == "H_M", c.metal, "H_S")
    c["d"] = c.dG_H_dft - c.dG_H_xtb
    n = c.groupby("key").d.transform("size")
    s = c.groupby("key").d.transform("sum")
    c = c[n >= 2].copy()
    c["cal_loo"] = c.dG_H_xtb + (s - c.d) / (n - 1)
    rows = []
    for w in HITS:
        y = (c.dG_H_dft.abs() <= w).astype(int)
        picked = c.cal_loo.abs() <= w
        score = -c.cal_loo.abs()
        auc = mannwhitneyu(score[y == 1], score[y == 0]).statistic / (y.sum() * (1 - y).sum())
        rows.append({"window": w, "pairs": len(c), "dft_hits": int(y.sum()), "base_rate": y.mean(),
                     "auc": auc, "picked": int(picked.sum()),
                     "precision": y[picked].mean(), "recall": picked[y == 1].mean(),
                     "enrichment": y[picked].mean() / y.mean()})
    res = pd.DataFrame(rows)
    rho = spearmanr(c.cal_loo, c.dG_H_dft)[0]
    raw_rho = spearmanr(c.dG_H_xtb, c.dG_H_dft)[0]
    res.to_csv(os.path.join(OUT, "approach_loo_skill.csv"), index=False, float_format="%.3f")
    return res, {"spearman_loo": rho, "spearman_raw": raw_rho, "mae_loo": (c.cal_loo - c.dG_H_dft).abs().mean(),
                 "mae_raw": (c.dG_H_xtb - c.dG_H_dft).abs().mean()}


def wall_hours(text):
    w = re.findall(r"PWSCF\s*:.*?CPU\s+(.*?)\s+WALL", text)
    if not w:
        return None
    v = w[-1]
    h, m, s = re.search(r"(\d+)h", v), re.search(r"(\d+)m", v), re.search(r"([\d.]+)s", v)
    return (int(h.group(1)) if h else 0) + (int(m.group(1)) if m else 0) / 60 + (float(s.group(1)) if s else 0) / 3600


def a6_cost():
    xtb_s = 0.0
    for f in glob.glob(os.path.join(DATA, "screen", "xtb*", "**", "*.json"), recursive=True):
        try:
            xtb_s += float(json.load(open(f)).get("seconds") or 0)
        except (json.JSONDecodeError, AttributeError, ValueError):
            pass
    def run_dir(motif):
        return motif.replace(":", "_").replace("=", "")

    base = os.path.join(ROOT, "dft", "runs", "graphene")
    sample = tuple(os.path.join(base, run_dir(m)) + os.sep
                   for m in pd.read_csv(os.path.join(DATA, "xtb_selected_sample.csv")).motif)
    dft_core_h, runs, per_site = 0.0, 0, {}
    for f in glob.glob(os.path.join(base, "**", "*.out*"), recursive=True):
        if os.path.basename(f) == "slurm.out":
            continue
        t = open(f, errors="ignore").read()
        n = re.search(r"running on\s+(\d+) processor", t)
        h = wall_hours(t)
        if n and h is not None:
            dft_core_h += int(n.group(1)) * h
            runs += 1
            m, state = os.path.relpath(f, base).split(os.sep)[:2]
            if f.startswith(sample) and (state == "bare" or state.startswith("H_")):   # not the spin check's runs
                per_site[m] = per_site.get(m, 0.0) + int(n.group(1)) * h
    # cost of one site with one H position, all jobs included: the random sample runs exactly that (bare and H, each
    # relaxed at Gamma and then SCF with k points), on the sites whose dG_H is in
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    done = d[d.enzyme.fillna("").str.startswith("xTB random sample") & d.dG_H.notna()].motif.map(run_dir)
    out = {"xtb_core_hours": xtb_s / 3600, "dft_core_hours_finished_outputs": dft_core_h, "dft_outputs": runs,
           "dft_core_hours_random_sample": sum(per_site.values()),
           "dft_core_hours_per_site_median": np.median([per_site[m] for m in done if m in per_site]),
           "dft_core_hours_per_site_mean": np.mean([per_site[m] for m in done if m in per_site])}
    pd.DataFrame([out]).to_csv(os.path.join(OUT, "approach_cost.csv"), index=False, float_format="%.1f")
    return out


def a7_dft_summary(path=os.path.join(DATA, "dgh_graphene.csv"), stab=os.path.join(DATA, "stability_graphene.csv")):
    """The DFT counts of the results text, for the sites picked for DFT and for the random sample separately: hits at
    the best H position (and whether the metal stayed in its vacancy there, largest metal-donor distance at most
    2.6 A), and stability for every site with E_f and U_diss (also those whose H structures are not finished)."""
    d = pd.read_csv(path)
    d["set"] = np.where(d.enzyme.fillna("").str.startswith("xTB random sample"), "random sample", "picked")
    sets = d.drop_duplicates("motif").set_index("motif").set
    d = d.dropna(subset=["dG_H"]).assign(a=lambda t: t.dG_H.abs())
    best = d.sort_values("a").drop_duplicates("motif").set_index("motif")
    st = pd.read_csv(stab).dropna(subset=["E_f"]).drop_duplicates("motif").set_index("motif")
    st["set"], st["a"] = sets.reindex(st.index), best.a.reindex(st.index)
    rows = []
    for name in ["picked", "random sample"]:
        g, s = best[best.set == name], st[st.set == name]
        hit, holds = g[g.a <= 0.2], s[s.E_f < 0]
        rows.append({"set": name, "sites": len(g), "metals": g.index.str.split("-").str[0].nunique(),
                     "hits_0.1": int((g.a <= 0.1).sum()), "hits_0.2": len(hit),
                     "hits_0.2_metal_in_vacancy": int((hit.max_M_X <= 2.6).sum()),
                     "hits_0.2_site_ok": int(hit.site_ok.astype(bool).sum()), "with_E_f": len(s),
                     "median_E_f": s.E_f.median(), "median_U_diss": s.U_diss.median(), "E_f_below_0": len(holds),
                     "and_U_diss_above_0": int((holds.U_diss > 0).sum()),
                     "and_hit_0.2": int(((holds.U_diss > 0) & (holds.a <= 0.2)).sum())})
    out = pd.DataFrame(rows)
    if path == os.path.join(DATA, "dgh_graphene.csv"):
        out.to_csv(os.path.join(OUT, "approach_dft_summary.csv"), index=False, float_format="%.3f")
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    pd.set_option("display.width", 220)
    print("A1 stage counts:")
    print(a1_counts().to_string(index=False))
    print("\nA2 coverage of the 96 N/S/O/C arrangements:")
    print(a2_coverage().to_string(index=False))
    print("\nA3 mapping fidelity (model minus enzyme):")
    print(a3_mapping().round(2).to_string(index=False))
    rates, tests, pred = a4_prospective()
    print("\nA4 DFT hit rates by how the site was picked:")
    print(rates.round(2).to_string(index=False))
    print(tests.round(4).to_string(index=False))
    print("recorded batch-3 predictions against DFT:", {k: round(v, 3) for k, v in pred.items()})
    res, rho = a5_loo()
    print("\nA5 leave-one-out skill of calibrated xTB on the xTB/DFT pairs:")
    print(res.round(3).to_string(index=False))
    print({k: round(v, 3) for k, v in rho.items()})
    print("\nA6 compute:", {k: round(v, 1) for k, v in a6_cost().items()})
    print("\nA7 DFT counts of the results text:")
    print(a7_dft_summary().round(2).to_string(index=False))


if __name__ == "__main__":
    main()
