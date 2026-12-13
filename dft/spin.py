"""Block 4: do other spin states change dG_H? Rule fixed before the runs (29 Oct 2026, dft/make_inputs.py spin).

    bash dft/sync.sh pull && python dft/analyse.py && python dft/spin.py      # -> data/dft_spin.csv, data/dft_spin.md

Each spin single point (<motif>/spin_<state>_<start>: the screen's relaxed geometry, 3x3x1 k, energy in relax.out) is
compared with the screen's SCF of the same structure. A start that ends more than 0.05 eV below the screen's state
counts as a lower spin state; it is then relaxed in that state and dG_H recomputed. dG_H with the lowest energy of each
structure at the screen's geometry is given as a first estimate of the change, the relaxed result (bare states:
<motif>/<bare>_<start>, dft/make_inputs.py spin_relax; dft/analyse.py takes it as the bare reference) next to it.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyse import DG_CORR, RUNS, SPIN_LOWER as LOWER, scf_energy   # noqa: E402

DATA = os.path.join(HERE, "..", "data")


def main():
    e_h2 = scf_energy(os.path.join(RUNS, "_ref", "H2", "scf.out"))[0]
    rows = []
    for path in sorted(glob.glob(os.path.join(RUNS, "*", "spin_*"))):
        site, name = os.path.split(path)
        state, start = name[len("spin_"):].rsplit("_", 1)
        e0, m0 = scf_energy(os.path.join(site, state, "scf.out"))
        e, m = scf_energy(os.path.join(path, "relax.out"))
        rows.append({"motif": json.load(open(os.path.join(path, "meta.json")))["motif"], "site": site, "state": state,
                     "start": start, "E_screen": e0, "mag_screen": m0, "E": e, "mag": m, "dE": e - e0,
                     "lower": e - e0 < -LOWER if np.isfinite(e) else np.nan})
    df = pd.DataFrame(rows)
    dgh = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    used = dgh[dgh.state == "H_M"].set_index("motif")
    out = []
    for motif, g in df.groupby("motif", sort=True):
        site = g.site.iloc[0]
        bare = g[g.state != "H_M"].state.iloc[0] if (g.state != "H_M").any() else "bare"
        e_b0 = scf_energy(os.path.join(site, bare, "scf.out"))[0]
        e_h0 = scf_energy(os.path.join(site, "H_M", "scf.out"))[0]
        e_b = min([e_b0] + g[(g.state == bare) & g.E.notna()].E.tolist())
        e_h = min([e_h0] + g[(g.state == "H_M") & g.E.notna()].E.tolist())
        pending = g.E.isna().any()
        dg0 = e_h0 - e_b0 - e_h2 / 2 + DG_CORR
        dg = e_h - e_b - e_h2 / 2 + DG_CORR
        # the lower bare states relaxed in that state (make_inputs.py spin_relax: <bare>_<start>, 3x3x1 SCF)
        lower = g[(g.state == bare) & g.lower.fillna(False).astype(bool)]
        relaxed = [scf_energy(os.path.join(site, "%s_%s" % (bare, s), "scf.out")) for s in lower.start]
        relaxed = [r for r in relaxed if np.isfinite(r[0])]
        e_r, m_r = min(relaxed) if relaxed else (np.nan, np.nan)
        out.append({"motif": motif, "runs": len(g), "pending": int(g.E.isna().sum()), "dG_H_screen": dg0,
                    "dG_H_lowest": np.nan if pending else dg, "change": np.nan if pending else dg - dg0,
                    "lower_states": len(lower), "relaxed_dE": e_r - e_b0, "mag_relaxed": m_r,
                    "dG_H_used": used.dG_H.get(motif, np.nan), "bare_ref": used.bare_ref.get(motif, "")})
    df.drop(columns="site").to_csv(os.path.join(DATA, "dft_spin.csv"), index=False, float_format="%.4f")
    res = pd.DataFrame(out)
    fmt = lambda v: "%+.3f" % v if np.isfinite(v) else "running"     # noqa: E731
    lines = ["# Other spin states at the screen's geometries (Block 4)", "",
             "| site | structure | start | magnetization screen -> start | E(start) - E(screen) (eV) |",
             "|---|---|---|---|---|"]
    lines += ["| %s | %s | %s | %+.1f -> %s | %s |" % (r.motif, r.state, r.start, r.mag_screen,
                                                   "%+.1f" % r.mag if np.isfinite(r.mag) else "-", fmt(r.dE))
              for r in df.itertuples()]
    lines += ["", "| site | dG_H screen | dG_H with the lowest single points | change | lower states (> %.2f eV) "
              "| relaxed in the lower state: E - E(screen) (magnetization) | dG_H used (bare reference) |" % LOWER,
              "|---|---|---|---|---|---|---|"]
    lines += ["| %s | %s | %s | %s | %d | %s | %s (%s) |" % (
        r.motif, fmt(r.dG_H_screen), fmt(r.dG_H_lowest), fmt(r.change), r.lower_states,
        "%s (%+.1f)" % (fmt(r.relaxed_dE), r.mag_relaxed) if np.isfinite(r.relaxed_dE) else
        "running" if r.lower_states else "-", fmt(r.dG_H_used), r.bare_ref) for r in res.itertuples()]
    lines += ["", "hs: the metal one muB above its screen moment, 1 muB on each N, O and S; nm: not spin-polarised. "
              "Single points at the screen's relaxed geometry, so a lower state would drop further on relaxation; "
              "a lower bare state is then relaxed in that state as in the screen (Gamma, then the 3x3x1 SCF; "
              "dft/make_inputs.py spin_relax). dG_H used: data/dgh_graphene.csv, whose bare reference is the lowest "
              "relaxed bare state, or a spin single point more than %.2f eV below it where the relaxation fell back "
              "into another state (dft/analyse.py)." % LOWER]
    open(os.path.join(DATA, "dft_spin.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
