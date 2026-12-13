"""Checks of the random DFT sample (data/xtb_selected_sample.csv, paper/open_questions.py Q5) run by run: jobs and
ionic steps, unconverged SCF steps, relaxations stopped at nstep, SCF iterations, magnetization (total, absolute, on the
metal), metal-donor distances against the start (bonds longer than 2.40 A, 2.75 A for S, are listed as broken), metal
height, and where the H ended. The bare states relaxed in a lower spin state (bare_hs, Block 4) are checked too, and
dG_H is the final value of data/dgh_graphene.csv (python dft/analyse.py first).

    bash dft/sync.sh pull && python dft/check_sample.py > data/paper/q5_checks.txt
"""
import glob
import json
import os
import re
import sys

import numpy as np
import pandas as pd
from ase.io import read

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import analyse as A  # noqa: E402

CUT = {"S": 2.75}      # longest acceptable M-donor bond (A); N, O, C: 2.40


def site_moment(text, i):
    """Moment on atom i (0-based) from the last 'Magnetic moment per site' block."""
    block = text[text.rfind("Magnetic moment per site"):]
    m = re.search(r"atom\s+%d \(R=[\d.]+\)\s+charge=\s*-?[\d.]+\s+magn=\s*(-?[\d.]+)" % (i + 1), block)
    return float(m.group(1)) if m else np.nan


def run_info(run, meta):
    r = {}
    relax = [open(p).read() for p in sorted(glob.glob(os.path.join(run, "relax.out*")))]
    allrel = "".join(relax)
    r["jobs"] = len(relax)
    r["ionic"] = allrel.count("number of scf cycles")
    r["scf_fail"] = allrel.count("convergence NOT achieved")
    r["maxstep"] = "maximum number of steps has been reached" in allrel
    e, mag = A.scf_energy(os.path.join(run, "scf.out"))
    r["E"], r["mag"] = e, mag
    if np.isfinite(e):
        t = open(os.path.join(run, "scf.out")).read()
        am = re.findall(r"absolute magnetization\s+=\s+(-?\d+\.\d+)", t)
        r["absmag"] = float(am[-1]) if am else np.nan
        r["m_M"] = site_moment(t, meta["imetal"])
        it = re.findall(r"convergence has been achieved in\s+(\d+) iterations", t)
        r["scf_iter"] = int(it[-1]) if it else np.nan
    fin = A.final_atoms(run)
    ini = read(os.path.join(run, "relax.in"), format="espresso-in")
    if fin is not None:
        d = A.describe(fin, meta)
        r.update(d)
        d0 = A.describe(ini, meta)
        r["dmax_M_X"] = d["max_M_X"] - d0["max_M_X"]
        r["dM_height"] = d["M_height"] - d0["M_height"]
        im, idon = meta["imetal"], meta["idonors"]
        dist = fin.get_distances(im, idon, mic=True)
        cut = np.array([CUT.get(fin[j].symbol, 2.40) for j in idon])
        r["broken"] = " ".join("%s%.2f" % (fin[j].symbol, x) for j, x, c in zip(idon, dist, cut) if x > c)
    return r


def main():
    sample = pd.read_csv(os.path.join(ROOT, "data", "xtb_selected_sample.csv"))
    e_h2, _ = A.scf_energy(os.path.join(A.RUNS, "_ref", "H2", "scf.out"))
    rows = []
    for s in sample.itertuples():
        motif_dir = os.path.join(A.RUNS, s.motif.replace(":", "_").replace("=", ""))
        for state in ("bare", "bare_hs", "H_M"):     # bare_hs: relaxed in a lower spin state (Block 4)
            run = os.path.join(motif_dir, state)
            if not os.path.exists(os.path.join(run, "scf.out")):
                continue
            meta = json.load(open(os.path.join(run, "meta.json")))
            rows.append(dict(motif=s.motif, metal=s.metal, group=s.group, state=state, pred=s.dG_H_cal,
                             xtb=s.dG_H, **run_info(run, meta)))
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    cols = ["motif", "state", "jobs", "ionic", "scf_fail", "maxstep", "scf_iter", "mag", "absmag", "m_M",
            "max_M_X", "dmax_M_X", "M_height", "dM_height", "broken", "H_partner", "H_dist"]
    print(df[[c for c in cols if c in df]].to_string(index=False, float_format="%.2f"))

    b = df[df.state == "bare"].set_index("motif")
    h = df[df.state == "H_M"].set_index("motif")
    pair = b[["metal", "group", "pred", "xtb", "E", "mag", "m_M"]].join(
        h[["E", "mag", "m_M", "H_partner", "H_dist"]], rsuffix="_H", how="inner").dropna(subset=["E", "E_H"])
    pair["dG_H_screen"] = pair.E_H - pair.E - e_h2 / 2 + A.DG_CORR
    final = pd.read_csv(os.path.join(ROOT, "data", "dgh_graphene.csv"))
    pair = pair.join(final[final.state == "H_M"].set_index("motif")[["bare_ref", "dG_H"]])
    pair["resid"] = pair.dG_H - pair.pred
    pair["dmag"] = pair.mag_H - pair.mag
    print("\nH2 reference %.4f eV; %d complete sites. dG_H: data/dgh_graphene.csv (bare reference bare_ref, after the "
          "spin check of Block 4); dG_H_screen: with the screen's bare run" % (e_h2, len(pair)))
    print(pair[["metal", "group", "xtb", "pred", "dG_H_screen", "dG_H", "bare_ref", "resid", "mag", "mag_H", "dmag",
                "m_M", "m_M_H", "H_partner", "H_dist"]].sort_values(["metal", "group"]).to_string(float_format="%.2f"))
    ok = pair[pair.H_partner == "M"]
    if len(ok):
        print("\nH on the metal: %d sites; MAE vs prediction %.2f eV, within 0.3 eV: %d of %d, mean residual %+.2f eV"
              % (len(ok), ok.resid.abs().mean(), (ok.resid.abs() <= 0.3).sum(), len(ok), ok.resid.mean()))


if __name__ == "__main__":
    main()
