"""The open questions of the preprint, on the data we already have (no new calculations).

    python paper/open_questions.py      # -> data/paper/*.csv and the numbers printed for paper/open_questions.md

Q1  Does nature's choice of first shell help? Every xTB site is labelled by its in-plane donor arrangement:
    native   the arrangement occurs in representative PDB entries for this metal (>= NATIVE_MIN entries),
    foreign  it reaches NATIVE_MIN entries only for other metals,
    absent   it stays below NATIVE_MIN entries for every metal (rare or absent in the PDB).
    Native against absent, within each calibrated metal, on |calibrated dG_H| (filters of screen/calibrate.py), with a
    stratified bootstrap interval and a stratified permutation p.
Q2  Does the answer survive the calibration error? Monte Carlo over the per-metal offsets (error of the mean) and the
    site scatter (leave-one-out MAE as a normal SD), the stratified difference recomputed per draw.
Q3  Stability as the second axis: xTB escape energy (metal in its site -> adatom on intact carbon) within each metal,
    native against absent, and the share of sites that are both near the optimum and hold their metal.
    Q3b: what the escape energy follows (site, donors), and whether it agrees with DFT (E_f, U_diss) where both exist.
Q4  Does the calibration treat the groups alike? Leave-one-out residuals of the xTB/DFT pairs by group.
Q5  The DFT plan that settles Q1 without selection bias: a seeded random sample per metal and group, from the sites
    that calibration error could still move into the window (|dG_H| <= POOL eV) and the metals calibrated to
    about 0.5 eV; sites further out count as misses for both groups.
    Q5 results: the sample against its record (calibration error on unselected sites, DFT hit rates per group,
    population hit rates), once the runs are in dft/analyse.py's table.
"""
import os
import sys

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(DATA, "paper")
sys.path.insert(0, os.path.join(ROOT, "screen"))
import xtb_scan as xs                    # noqa: E402
from calibrate import canonical          # noqa: E402

NATIVE_MIN = 5          # entries, as MIN_ENTRIES of the scan; 1 and 20 as sensitivity
WINDOWS = [0.2, 0.3, 0.5]
ESCAPE = {"800 C": 3.5, "1000 C": 4.2}  # eV: about 38 kT, an hour at the pyrolysis temperature (screen/xtb_stability.py)
N_BOOT, N_PERM, N_MC = 4000, 10000, 2000
DFT_METALS = ["Co", "Cu", "Fe", "Ni", "Zn"]   # leave-one-out MAE <= 0.53 eV; Mo and W (1.0-1.2 eV) need anchors first
POOL, K_DFT = 0.8, 5
CORE_H_SITE = 35        # median core-hours of one bare + one H relaxation on Curta (dft/runs/graphene)
SAMPLE = "xTB random sample"   # label of the sample runs in data/dgh_graphene.csv
DETACH = 2.6            # A: a metal-donor distance beyond this is a lost donor (the xTB filter on the bare site)
rng = np.random.default_rng(2026)


def environments_by_metal():
    """(metal, site, donor order up to symmetry) -> representative entries, from the PDB sweep."""
    s = pd.read_parquet(os.path.join(DATA, "complete", "sites.parquet"),
                        columns=["entry_id", "metal", "is_representative", "preferred_site",
                                 "dv_formula", "dv_isomer", "sv_formula"])
    s = s[s.is_representative & s.metal.isin(xs.METALS) & s.preferred_site.isin(["DV", "SV"])]
    s["formula"] = np.where(s.preferred_site == "DV", s.dv_formula, s.sv_formula)
    s["isomer"] = np.where(s.preferred_site == "DV", s.dv_isomer.fillna(""), "")
    s = s[s.formula.notna() & ~s.formula.str.contains("Se|Cl", regex=True)]
    env = s.groupby(["metal", "formula", "preferred_site", "isomer"]).entry_id.nunique().reset_index(name="entries")
    out = {}
    for r in env.itertuples():
        iso = xs.builder_isomer(r.formula, r.isomer) if r.preferred_site == "DV" else None
        arr = xs.arrangement("%s-%s:%s%s" % (r.metal, r.formula, r.preferred_site, ":" + iso if iso else ""))
        if arr is not None:
            out[arr] = out.get(arr, 0) + r.entries
    return out


def label(motifs, env, native_min=NATIVE_MIN):
    """native / foreign / absent for each motif (None for axial ligands and non-N/S/O/C donors)."""
    seen = {a[1:] for a, n in env.items() if n >= native_min}
    rows = []
    for m in motifs:
        arr = xs.arrangement(m)
        if arr is None:
            rows.append(None)
        elif env.get(arr, 0) >= native_min:
            rows.append("native")
        else:
            rows.append("foreign" if arr[1:] in seen else "absent")
    return pd.Series(rows, index=motifs.index)


def calibrated_sites():
    """Best H position per site, calibrated, with the candidate filters of screen/calibrate.py except the C cap."""
    x = pd.read_csv(os.path.join(DATA, "xtb_scan.csv"))
    off = pd.read_csv(os.path.join(DATA, "xtb_offsets.csv"))
    used = off[off.used]
    om = used[used.state == "H_M"].set_index("metal")
    os_ = used[used.state == "H_S"].iloc[0]
    x["metal"] = x.motif.str.split("-").str[0]
    ok = x.converged.astype(bool) & x.bare_converged.astype(bool) & x.dG_H.notna()
    intended = np.where(x.state == "H_M", x.H_partner == "M", x.H_partner.astype(str).str.endswith("(donor)"))
    x = x[ok & intended & (x.max_M_X_bare <= 2.6)].copy()
    hm = x.state == "H_M"
    x["offset"] = np.where(hm, x.metal.map(om.offset), os_.offset)
    x["off_n"] = np.where(hm, x.metal.map(om.n_pairs), os_.n_pairs)
    x["loo"] = np.where(hm, x.metal.map(om.loo_mae), os_.loo_mae)
    x["cal"] = x.dG_H + x.offset
    x = x[x.cal.notna() & x.metal.isin(om.index)]       # metals with their own H-on-metal offset only
    x["a"] = x.cal.abs()
    x = x.sort_values("a").drop_duplicates("motif").reset_index(drop=True)
    formula = x.motif.str.split("-").str[1].str.split(":").str[0]
    x["n_C"] = formula.str.extract(r"C(\d*)(?![a-z])")[0].map(lambda v: 0 if pd.isna(v) else int(v or 1))
    return x


def _sdiff(m, isa, v, nm):
    """Stratified difference on arrays: m metal codes, isa True for group a, v values."""
    na, nb = np.bincount(m, isa, nm), np.bincount(m, ~isa, nm)
    sa, sb = np.bincount(m, v * isa, nm), np.bincount(m, v * ~isa, nm)
    ok = (na > 0) & (nb > 0)
    w = na[ok] * nb[ok] / (na[ok] + nb[ok])
    return np.sum(w * (sa[ok] / na[ok] - sb[ok] / nb[ok])) / w.sum()


def stratified_diff(df, value, a="native", b="absent"):
    """Weighted mean over metals of mean(value | a) - mean(value | b); weights n_a n_b / (n_a + n_b)."""
    df = df[df.group.isin([a, b])]
    m = pd.factorize(df.metal)[0]
    return _sdiff(m, (df.group == a).to_numpy(), df[value].to_numpy(float), m.max() + 1)


def compare(df, value, a="native", b="absent"):
    """Point estimate, stratified bootstrap 95% interval and two-sided stratified permutation p."""
    df = df[df.group.isin([a, b])]
    df = df[df.groupby("metal").group.transform("nunique") == 2]
    m = pd.factorize(df.metal)[0]
    nm = m.max() + 1
    isa, v = (df.group == a).to_numpy(), df[value].to_numpy(float)
    est = _sdiff(m, isa, v, nm)
    cells = [np.flatnonzero((m == k) & (isa == s)) for k in range(nm) for s in (True, False)]
    boot = np.empty(N_BOOT)
    for k in range(N_BOOT):
        i = np.concatenate([rng.choice(c, len(c)) for c in cells])
        boot[k] = _sdiff(m[i], isa[i], v[i], nm)
    strata = [np.flatnonzero(m == k) for k in range(nm)]
    perm = np.empty(N_PERM)
    for k in range(N_PERM):
        shuffled = isa.copy()
        for i in strata:
            shuffled[i] = rng.permutation(shuffled[i])
        perm[k] = _sdiff(m, shuffled, v, nm)
    pval = (np.sum(np.abs(perm) >= abs(est) - 1e-12) + 1) / (N_PERM + 1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return {"value": value, "a": a, "b": b, "metals": df.metal.nunique(), "n_a": int((df.group == a).sum()),
            "n_b": int((df.group == b).sum()), "diff": est, "lo": lo, "hi": hi, "p_perm": pval}


def per_metal(df, cols):
    rows = []
    for (metal, group), g in df.groupby(["metal", "group"]):
        rows.append({"metal": metal, "group": group, "sites": len(g), **{c: g[c].mean() for c in cols}})
    return pd.DataFrame(rows)


def q1(x):
    for w in WINDOWS:
        x["near_%.1f" % w] = (x.a <= w).astype(float)
    cols = ["near_%.1f" % w for w in WINDOWS]
    pm = per_metal(x, cols + ["a"]).rename(columns={"a": "mean_abs_dG"})
    pm.to_csv(os.path.join(OUT, "q1_per_metal.csv"), index=False, float_format="%.3f")
    rows = []
    for subset, d in [("all", x), ("n_C<=1", x[x.n_C <= 1])]:
        for c in cols + ["a"]:
            for a, b in [("native", "absent"), ("native", "foreign"), ("foreign", "absent")]:
                rows.append({"subset": subset, **compare(d, c, a, b)})
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(OUT, "q1_tests.csv"), index=False, float_format="%.4f")
    return pm, res


def q1_sensitivity(x, env):
    rows = []
    for nmin in [1, 2, 5, 20]:
        d = x.assign(group=label(x.motif, env, nmin))
        for c in ["near_0.3", "a"]:
            rows.append({"native_min": nmin, **compare(d, c)})
    res = pd.DataFrame(rows)
    res.to_csv(os.path.join(OUT, "q1_native_threshold.csv"), index=False, float_format="%.4f")
    return res


def q2(x):
    """Draw the calibration error: one offset error per metal (and for H on S), one scatter term per site."""
    d = x[x.group.isin(["native", "absent"])].copy()
    d = d[d.groupby("metal").group.transform("nunique") == 2]
    sd_site = d.loo.to_numpy() * np.sqrt(np.pi / 2)        # MAE -> SD of a normal error
    key = np.where(d.state == "H_M", d.metal, "H_S")
    keys = np.unique(key)
    sd_off = pd.Series(sd_site / np.sqrt(d.off_n.to_numpy()), index=key).groupby(level=0).first()
    out = []
    for _ in range(N_MC):
        shift = dict(zip(keys, rng.normal(0, sd_off[keys])))
        cal = d.cal.to_numpy() + np.vectorize(shift.get)(key) + rng.normal(0, sd_site)
        d["near_mc"] = (np.abs(cal) <= 0.3).astype(float)
        out.append(stratified_diff(d, "near_mc"))
    out = np.array(out)
    res = {"draws": N_MC, "median": np.median(out), "lo": np.percentile(out, 2.5), "hi": np.percentile(out, 97.5),
           "share_positive": (out > 0).mean()}
    pd.DataFrame([res]).to_csv(os.path.join(OUT, "q2_calibration_mc.csv"), index=False, float_format="%.4f")
    return res


def q3(x, env):
    st = pd.read_csv(os.path.join(DATA, "xtb_stability.csv"))
    st = st[st.converged.astype(bool) & (st.max_M_X <= 2.6) & st.metal.isin(xs.METALS)].copy()
    st["group"] = label(st.motif, env)
    for name, e in ESCAPE.items():
        st["holds_" + name.split()[0]] = (st.E_escape >= e).astype(float)
    cols = ["holds_800", "holds_1000", "E_escape"]
    pm = per_metal(st, cols)
    j = x.merge(st[["motif", "E_escape"]], on="motif")
    j["active_and_holds"] = ((j.a <= 0.3) & (j.E_escape >= ESCAPE["800 C"])).astype(float)
    rows = []
    for subset, keep_st, keep_j in [("all", st.n_C >= 0, j.n_C >= 0), ("n_C<=1", st.n_C <= 1, j.n_C <= 1)]:
        rows += [{"subset": subset, **compare(st[keep_st], c)} for c in cols]
        rows.append({"subset": subset, **compare(j[keep_j], "active_and_holds")})
    res = pd.DataFrame(rows)
    pm.to_csv(os.path.join(OUT, "q3_per_metal.csv"), index=False, float_format="%.3f")
    res.to_csv(os.path.join(OUT, "q3_tests.csv"), index=False, float_format="%.4f")
    joint = per_metal(j, ["active_and_holds"])
    return pm, res, joint, st


def q3b(st, env):
    """Escape energy against site and donors (metal fixed effects), the group left over, and the DFT check."""
    from scipy.stats import spearmanr
    comp = st.groupby("group").agg(sites=("motif", "size"), share_SV=("site", lambda v: (v == "SV").mean()),
                                   n_N=("n_N", "mean"), n_S=("n_S", "mean"), n_O=("n_O", "mean"),
                                   n_C=("n_C", "mean"), E_escape=("E_escape", "median"))
    X = pd.get_dummies(st.metal, dtype=float).assign(SV=(st.site == "SV").astype(float), n_S=st.n_S, n_O=st.n_O,
                                                      n_C=st.n_C)
    coef = np.linalg.lstsq(X.to_numpy(), st.E_escape.to_numpy(), rcond=None)[0]
    terms = dict(zip(X.columns[-4:], coef[-4:]))
    comp["residual"] = (st.E_escape - X.to_numpy() @ coef).groupby(st.group).mean()
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv")).drop_duplicates("motif")
    d = d[d.E_f.notna()].copy()
    d["group"] = label(d.motif, env)
    d["holds"] = d.E_f < 0
    d["holds_in_water"] = (d.E_f < 0) & (d.U_diss > 0)
    dft = d.groupby("group").agg(sites=("motif", "size"), E_f=("E_f", "median"), U_diss=("U_diss", "median"),
                                 holds=("holds", "sum"), holds_in_water=("holds_in_water", "sum"))
    j = d.merge(st[["motif", "E_escape"]], on="motif")
    rho = {"pairs": len(j), "rho_E_f": spearmanr(j.E_escape, j.E_f)[0], "rho_U_diss": spearmanr(j.E_escape, j.U_diss)[0]}
    comp.to_csv(os.path.join(OUT, "q3b_composition.csv"), float_format="%.3f")
    dft.to_csv(os.path.join(OUT, "q3b_dft_stability.csv"), float_format="%.3f")
    return comp, terms, dft, rho


def q4(env):
    """Per-pair leave-one-out residual of the per-metal offset, by group."""
    c = pd.read_csv(os.path.join(DATA, "xtb_calibration.csv"))
    c["metal"] = c.motif_dft.str.split("-").str[0]
    c["key"] = np.where(c.state_dft == "H_M", c.metal, "H_S")
    c["d"] = c.dG_H_dft - c.dG_H_xtb
    n = c.groupby("key").d.transform("size")
    s = c.groupby("key").d.transform("sum")
    c = c[n >= 2].copy()
    c["loo_resid"] = (c.d - (s - c.d) / (n - 1)).abs()
    c["group"] = label(c.motif_dft, env)
    res = c.groupby("group").loo_resid.agg(["size", "mean", "median"])
    c.to_csv(os.path.join(OUT, "q4_calibration_residuals.csv"), index=False, float_format="%.3f")
    return res


def q5(x, st):
    """Seeded random DFT sample: per metal of DFT_METALS, K_DFT native and K_DFT absent sites from the converged,
    metal-holding sites within POOL eV and without DFT yet (not the best ones). The record of the DFT batch,
    data/xtb_selected_sample.csv (as data/xtb_selected.csv for batch 3), is written once and then kept. The pool
    leaves out the sites with DFT from before the sample, so the draw repeats once the sample runs are in; a draw
    that no longer matches the record (new calibration, new DFT batch) is reported."""
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    done = set(d.motif[~d.enzyme.fillna("").str.startswith(SAMPLE)].map(canonical))
    pool = x[x.group.isin(["native", "absent"]) & x.metal.isin(DFT_METALS) & (x.a <= POOL)
             & ~x.motif.map(canonical).isin(done)]
    pool = pool[pool.groupby("metal").group.transform("nunique") == 2]
    pick = pool.sample(frac=1, random_state=2026).groupby(["metal", "group"]).head(K_DFT)
    pick = pick.merge(st[["motif", "E_escape"]], on="motif", how="left")
    cols = ["metal", "group", "motif", "state", "cal", "E_escape"]
    pick[cols].sort_values(["metal", "group", "motif"]).to_csv(os.path.join(OUT, "q5_dft_sample.csv"),
                                                                 index=False, float_format="%.3f")
    record = os.path.join(DATA, "xtb_selected_sample.csv")
    if not os.path.exists(record):
        rec = pick.rename(columns={"cal": "dG_H_cal"}).sort_values(["metal", "group", "motif"])
        rec["label"] = "xTB random sample, " + rec.group
        rec[["motif", "state", "dG_H", "dG_H_cal", "metal", "group", "label"]].to_csv(record, index=False,
                                                                                    float_format="%.3f")
    elif sorted(pd.read_csv(record).motif) != sorted(pick.motif):
        print("WARNING: the draw no longer reproduces %s (calibration or DFT set changed)" % record)
    size = pool.groupby(["metal", "group"]).size().unstack(fill_value=0)
    return pick[cols], len(pick) * CORE_H_SITE, size


def q5_sites():
    """The recorded sample sites with their DFT result: error = DFT dG_H - recorded prediction (same site and H
    position), hit_w = |DFT dG_H| <= w, h_moved (the H ended on another atom than the metal) and detached (a
    metal-donor distance beyond DETACH in the bare or the H structure)."""
    rec = pd.read_csv(os.path.join(DATA, "xtb_selected_sample.csv")).rename(columns={"dG_H": "dG_H_xtb"})
    d = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    d = d[d.enzyme.fillna("").str.startswith(SAMPLE)]
    x = pd.read_csv(os.path.join(DATA, "xtb_scan.csv"))[["motif", "state", "max_M_X"]]
    s = rec.merge(d[["motif", "state", "dG_H", "H_partner", "max_M_X", "max_M_X_bare", "site_check_bare", "site_check",
                     "site_ok"]]
                  .rename(columns={"dG_H": "dG_H_dft"}), on=["motif", "state"], how="left") \
        .merge(x.rename(columns={"max_M_X": "max_M_X_xtb"}), on=["motif", "state"], how="left")
    s["error"] = s.dG_H_dft - s.dG_H_cal
    s["abs_error"] = s.error.abs()
    s["h_moved"] = s.H_partner.notna() & s.H_partner.ne("M")
    s["detached"] = s[["max_M_X", "max_M_X_bare"]].max(axis=1) > DETACH
    s["open_in_xtb"] = s.max_M_X_xtb > DETACH       # the xTB H structure already had the long bond
    s["intact"] = ~s.h_moved & ~s.detached
    # bonding check of dft/analyse.py (check_sites.classify, 12-11): also catches a metal bonded to a non-donor sheet
    # atom ("extra"), which the 2.6 A rule misses
    s["not_built"] = s.site_ok.eq(False)
    for w in WINDOWS:
        s["hit_%.1f" % w] = (s.dG_H_dft.abs() <= w).astype(float)
        s["intact_hit_%.1f" % w] = s["hit_%.1f" % w] * s.intact     # active and still the intended metal site
        s["strict_hit_%.1f" % w] = s["intact_hit_%.1f" % w] * ~s.not_built   # and passes the bonding check
    s.to_csv(os.path.join(OUT, "q5_sample_sites.csv"), index=False, float_format="%.3f")
    return s[s.dG_H_dft.notna()].copy()


def population_diff(s, x, value):
    """Population hit rate per metal and group: share of its calibrated sites within POOL eV times the sample mean of
    value (sites further out count as misses). Native minus absent, weighted over metals as in Q1 by the population
    counts, with a bootstrap over the sample sites of each cell; the per-group rates pool the metals by site count."""
    x = x[x.metal.isin(DFT_METALS) & x.group.isin(["native", "absent"])]
    pop = x.groupby(["metal", "group"]).a.agg(N="size", share=lambda a: (a <= POOL).mean())
    cells = {k: g[value].to_numpy(float) for k, g in s.groupby(["metal", "group"])}
    metals = [m for m in DFT_METALS if (m, "native") in cells and (m, "absent") in cells]

    def diff(rate):
        n_a = pop.N.loc[[(m, "native") for m in metals]].to_numpy()
        n_b = pop.N.loc[[(m, "absent") for m in metals]].to_numpy()
        w = n_a * n_b / (n_a + n_b)
        return np.sum(w * np.array([rate[(m, "native")] - rate[(m, "absent")] for m in metals])) / w.sum()

    rate = {k: pop.share[k] * v.mean() for k, v in cells.items()}
    boot = np.array([diff({k: pop.share[k] * rng.choice(v, len(v)).mean() for k, v in cells.items()})
                     for _ in range(N_BOOT)])
    by_group, window = {}, {}
    for g in ["native", "absent"]:
        n = np.array([pop.N[(m, g)] for m in metals])
        by_group[g] = np.sum(n * np.array([rate[(m, g)] for m in metals])) / n.sum()
        window[g] = np.sum(n * np.array([pop.share[(m, g)] for m in metals])) / n.sum()
    return {"value": value, "metals": len(metals), "window_native": window["native"], "window_absent": window["absent"],
            "rate_native": by_group["native"], "rate_absent": by_group["absent"],
            "diff": diff(rate), "lo": np.percentile(boot, 2.5), "hi": np.percentile(boot, 97.5)}


def q5_results(x):
    """Calibration error on the unselected sites, for every site with DFT and for the intact ones (H on the metal,
    all donors kept); native against absent on the DFT hit rate, counting every site (hit_w) or only active sites
    that stayed intact (intact_hit_w: a site that falls apart counts as a miss)."""
    s = q5_sites()
    off = pd.read_csv(os.path.join(DATA, "xtb_offsets.csv"))
    loo = off[off.used & (off.state == "H_M")].set_index("metal").loo_mae
    err = []
    for subset, d in [("all", s), ("intact", s[s.intact])]:
        for keys, g in [(("all", "all"), d)] + [((m, "all"), g) for m, g in d.groupby("metal")] \
                + [(("all", grp), g) for grp, g in d.groupby("group")]:
            err.append({"subset": subset, "metal": keys[0], "group": keys[1], "sites": len(g),
                        "mae": g.abs_error.mean(), "mean_error": g.error.mean(),
                        "within_0.3_of_prediction": (g.abs_error <= 0.3).mean(),
                        "loo_mae_calibration": loo.get(keys[0], np.nan),
                        **{"hit_%.1f" % w: g["hit_%.1f" % w].mean() for w in WINDOWS},
                        **{"intact_hit_%.1f" % w: g["intact_hit_%.1f" % w].mean() for w in WINDOWS}})
    values = ["hit_%.1f" % w for w in WINDOWS] + ["intact_hit_%.1f" % w for w in WINDOWS] + \
        ["strict_hit_%.1f" % w for w in WINDOWS]
    tests = [compare(s, c) for c in values + ["abs_error"]]
    pop = [population_diff(s, x, c) for c in values]
    err, tests, pop = pd.DataFrame(err), pd.DataFrame(tests), pd.DataFrame(pop)
    err.to_csv(os.path.join(OUT, "q5_calibration_error.csv"), index=False, float_format="%.3f")
    tests.to_csv(os.path.join(OUT, "q5_tests.csv"), index=False, float_format="%.4f")
    pop.to_csv(os.path.join(OUT, "q5_population.csv"), index=False, float_format="%.4f")
    return s, err, tests, pop


def main():
    os.makedirs(OUT, exist_ok=True)
    pd.set_option("display.width", 200)
    env = environments_by_metal()
    x = calibrated_sites()
    x["group"] = label(x.motif, env)
    x = x[x.group.notna()]
    print("calibrated xTB sites by metal and group:")
    print(x.groupby(["metal", "group"]).size().unstack(fill_value=0))

    pm, res = q1(x)
    print("\nQ1 per metal (share with |dG_H| <= w; mean |dG_H|, eV):")
    print(pm.pivot(index="metal", columns="group", values=["near_0.3", "mean_abs_dG", "sites"]).round(2))
    print("\nQ1 stratified differences (a - b):")
    print(res.round(3).to_string(index=False))
    print("\nQ1 native threshold:")
    print(q1_sensitivity(x, env).round(3).to_string(index=False))

    print("\nQ2 calibration Monte Carlo, native - absent in share within 0.3 eV:", {k: round(v, 3) for k, v in q2(x).items()})

    pm3, res3, joint, st = q3(x, env)
    print("\nQ3 stability per metal:")
    print(pm3.pivot(index="metal", columns="group", values=["holds_800", "E_escape", "sites"]).round(2))
    print(res3.round(3).to_string(index=False))
    print("both near the optimum and holding the metal at 800 C:")
    print(joint.pivot(index="metal", columns="group", values="active_and_holds").round(2))

    comp, terms, dft, rho = q3b(st, env)
    print("\nQ3b composition by group (escape-energy residual after metal, site and donors):")
    print(comp.round(2))
    print("escape energy terms (eV):", {k: round(v, 2) for k, v in terms.items()})
    print("DFT stability by group:")
    print(dft.round(2))
    print("xTB escape energy against DFT:", {k: round(v, 2) for k, v in rho.items()})

    print("\nQ4 calibration residuals by group (eV):")
    print(q4(env).round(3))

    pick, core_h, size = q5(x, st)
    print("\nQ5 pool (|dG_H| <= %.1f eV, no DFT yet):" % POOL)
    print(size)
    print("DFT sample: %d sites, about %d core-hours (%d per site)" % (len(pick), core_h, CORE_H_SITE))
    print(pick.groupby(["metal", "group"]).size().unstack(fill_value=0))

    s, err, tests, pop = q5_results(x)
    print("\nQ5 results: %d of %d sites with DFT; H left the metal at %d, a donor lost at %d (already in the xTB H "
          "structure at %d), intact %d" % (len(s), len(pd.read_csv(os.path.join(DATA, "xtb_selected_sample.csv"))),
                                           s.h_moved.sum(), s.detached.sum(), (s.detached & s.open_in_xtb).sum(),
                                           s.intact.sum()))
    print(s[~s.intact].groupby("metal").agg(h_moved=("h_moved", "sum"), detached=("detached", "sum"),
                                            open_in_xtb=("open_in_xtb", "sum")).to_string())
    print(err.round(2).to_string(index=False))
    print("native - absent in the sample:")
    print(tests.round(3).to_string(index=False))
    print("native - absent in the population (window share x sample hit rate):")
    print(pop.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
