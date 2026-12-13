"""xTB re-relax of the sites the bonding check flagged in the DFT ranking, started from the fixed builder (12-11).

    python screen/xtb_rerelax.py jobs              # site_ok False in data/dgh_graphene.csv -> data/xtb_rerelax_jobs.json
    python screen/xtb_rerelax.py shard <k> <n>     # structures k, k+n, ... (one array task on Curta)
    python screen/xtb_rerelax.py check             # classify the new geometries -> data/xtb_rerelax_check.csv
    python screen/xtb_rerelax.py pbe               # per flagged DFT H state: PBE re-relax or not -> data/xtb_rerelax_needs_pbe.csv

Same settings as screen/xtb_scan.py (GFN2-xTB, 1000 K, BFGS 0.05 eV/A, 400 steps, one fixed C anchor); results in
data/screen/xtb_rerelax/. Per motif: bare + the H states of h_sites (H_Mt is the special Ni-O4 run, not here) + H2.

needs_pbe per (motif, state): the DFT geometry is flagged (site_check != ok) but the new xTB geometry from the fixed
builder is intact -> a PBE-D3 re-relax from the new xTB geometry gives the built site. If the new xTB geometry is
also broken, the site does not hold in this cell (keep it flagged, no PBE). Bare and H states are judged separately.
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
from ase.io import read

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(ROOT, "materials", "graphene")]
import xtb_scan                                   # noqa: E402
from check_sites import classify                  # noqa: E402
from sites import build, h_sites                  # noqa: E402

xtb_scan.OUT = os.path.join(ROOT, "data", "screen", "xtb_rerelax")   # relax() writes here
JOBS = os.path.join(ROOT, "data", "xtb_rerelax_jobs.json")
CHECK = os.path.join(ROOT, "data", "xtb_rerelax_check.csv")
DGH = os.path.join(ROOT, "data", "dgh_graphene.csv")
NEEDS = os.path.join(ROOT, "data", "xtb_rerelax_needs_pbe.csv")


def jobs():
    d = pd.read_csv(DGH)
    motifs = sorted(d[d.site_ok == False].motif.unique())   # noqa: E712
    out, failed = [("H2", "ref")], []
    for m in motifs:
        try:
            atoms, info = build(m)                # gate on: a start geometry that still fails is reported, not run
        except ValueError as exc:
            failed.append((m, str(exc)))
            continue
        out += [(m, "bare")] + [(m, "H_" + s) for s in h_sites(info, atoms)]
    json.dump(out, open(JOBS, "w"))
    print("%d structures of %d motifs -> %s" % (len(out), len(motifs) - len(failed), JOBS))
    for m, e in failed:
        print("  builder gate fails:", m, e)


def check():
    d = pd.read_csv(DGH)
    rows = []
    for f in sorted(glob.glob(os.path.join(xtb_scan.OUT, "*", "*.json"))):
        r = json.load(open(f))
        if r["motif"] == "H2":
            continue
        row = {k: r.get(k) for k in ("motif", "state", "energy", "converged", "steps", "seconds", "error")}
        xyz = f[:-5] + ".xyz"
        if r.get("energy") is not None and os.path.exists(xyz):
            info = build(r["motif"], gate=False)[1]
            c = classify(read(xyz), info["imetal"], info["idonors"])
            row.update(xtb_check=c["kind"] if c else "ok", xtb_note=c["text"] if c else "",
                       max_M_X=r.get("max_M_X"), M_height=r.get("M_height"), H_partner=r.get("H_partner"))
        rows.append(row)
    x = pd.DataFrame(rows)
    bare = x[x.state == "bare"].set_index("motif").xtb_check
    # DFT flags: bare per motif, H per state
    dft_bare = d.groupby("motif").site_check_bare.first()
    dft_h = d.set_index(["motif", "state"]).site_check
    x["dft_check"] = [dft_bare.get(m) if s == "bare" else dft_h.get((m, s)) for m, s in zip(x.motif, x.state)]
    x["xtb_bare_check"] = x.motif.map(bare)
    intact = x.xtb_check.eq("ok") & (x.state.eq("bare") | x.xtb_bare_check.eq("ok"))
    flagged = x.dft_check.notna() & x.dft_check.ne("ok")
    x["needs_pbe"] = flagged & intact
    x["verdict"] = np.select([x.xtb_check.isna(), x.needs_pbe, flagged & ~intact, x.dft_check.isna()],
                             ["xtb failed", "PBE re-relax", "breaks in xTB too", "no DFT state"], "DFT already ok")
    x.sort_values(["motif", "state"]).to_csv(CHECK, index=False, float_format="%.4f")
    print(x.verdict.value_counts().to_string())
    print("%d structures, %d need a PBE re-relax (%d motifs) -> %s"
          % (len(x), x.needs_pbe.sum(), x[x.needs_pbe].motif.nunique(), CHECK))
    return x


def pbe():
    """Per flagged DFT H state (site_ok False): PBE-D3 re-relax of bare and/or H if both new xTB geometries are intact,
    else 'breaks in xTB' (the built site does not hold; xTB is a weaker test than DFT, so this is a hint, not proof)."""
    x = pd.read_csv(CHECK).set_index(["motif", "state"]).xtb_check
    d = pd.read_csv(DGH)
    rows = []
    for _, r in d[d.site_ok == False].iterrows():         # noqa: E712
        xb, xh = x.get((r.motif, "bare")), x.get((r.motif, r.state))
        if r.state == "H_Mt":
            a = "H_Mt (no xTB)"
        elif pd.isna(xb) or pd.isna(xh):
            a = "xtb failed"
        elif xb == "ok" and xh == "ok":
            a = "PBE: " + "+".join(k for k, c in [("bare", r.site_check_bare), ("H", r.site_check)] if c != "ok")
        else:
            a = "breaks in xTB (" + ("bare " + xb if xb != "ok" else "H " + xh) + ")"
        rows.append(dict(motif=r.motif, state=r.state, dft_bare=r.site_check_bare, dft_H=r.site_check,
                         xtb_bare=xb, xtb_H=xh, action=a))
    t = pd.DataFrame(rows).sort_values(["action", "motif", "state"])
    t.to_csv(NEEDS, index=False)
    p = t[t.action.str.startswith("PBE")]
    n_bare = p[p.action.str.contains("bare")].motif.nunique()
    n_h = p.action.str.endswith("H").sum()
    print(t.action.value_counts().to_string())
    print("PBE-D3 re-relax: %d motifs, %d bare + %d H structures -> %s" % (p.motif.nunique(), n_bare, n_h, NEEDS))
    return t


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "pbe":
        pbe()
    elif mode == "jobs":
        jobs()
    elif mode == "shard":
        k, n = int(sys.argv[2]), int(sys.argv[3])
        xtb_scan.run([tuple(j) for j in json.load(open(JOBS))][k::n])
    elif mode == "check":
        check()
    else:
        sys.exit(__doc__)
