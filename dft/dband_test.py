"""d-band descriptor test (12-11): do metal d-band quantities of the bare site predict dG_H across all sites?

    python dft/lowdin.py runs/graphene/*/pdos_scf_bare      # -> data/pdos_lowdin_all.csv (charges, d moments)
    python dft/dband_test.py                                # -> data/dband_descriptors.csv, data/dband_test.csv

Descriptors from projwfc.x on the bare 3x3x1 SCF (pdos_scf_bare/pdos_scf.tgz, dft/pdos_inputs.py all; for the two Co
sites pdos_k4_bare/pdos_scf.tgz, the same calculation), E_F of that SCF (relax.out), metal d PDOS (sum over m):
  eps_d, eps_up, eps_dn   centre of the d band, total and per spin, window -10..5 eV (as dft/pdos_dband.py)
  w_d                     d-band width, sqrt of the second moment in the same window
  n_d, m_d                occupied d states (-15..0 eV), up + down and up - down
  pol_d, q_M              Löwdin d polarisation and metal charge (data/pdos_lowdin_all.csv)
  mag_bare                total moment of the bare SCF (data/dgh_graphene.csv)
Target: dG_H of H on the metal (state H_M, site_ok) in data/dgh_graphene.csv (one row per motif).
Literature (project.md 12-11): Fung 2020 SISSO on M-N4 sites, test RMSE 0.37 eV (KRR 0.26); spin-moment fits of
Wang 2023 / Tan 2025 on 3-5 points. Models are ordinary least squares, scored by leave-one-out RMSE; "metal" = one
mean per element (one-hot), the baseline any d-band model has to beat, since the metal alone sets most of eps_d.
"""
import glob
import io
import json
import os
import re
import tarfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUNS = os.path.join(HERE, "runs", "graphene")
D = lambda f: os.path.join(ROOT, "data", f)                         # noqa: E731
WIN, OCC = (-10, 5), (-15, 0)


def fermi(d):
    e = re.findall(r"the Fermi energy is\s+(-?[\d.]+)", open(os.path.join(d, "relax.out")).read())
    return float(e[-1]) if e else np.nan


def dband(d, imetal, metal):
    t = tarfile.open(os.path.join(d, "pdos_scf.tgz"))
    names = [n for n in t.getnames() if re.search(r"atm#%d\(%s\)_wfc#\d+\(d\)$" % (imetal + 1, metal), n)]
    up = dn = None
    for n in names:                          # sum over d shells (one per metal here)
        raw = t.extractfile(n).read().decode()
        a = np.loadtxt(io.StringIO(raw), comments="#")
        spin = "ldosup" in raw.split("\n")[0]
        u, w = (a[:, 1], a[:, 2]) if spin else (a[:, 1] / 2, a[:, 1] / 2)
        up, dn = (u, w) if up is None else (up + u, dn + w)
    e = a[:, 0] - fermi(d)
    w = (e > WIN[0]) & (e < WIN[1])
    o = (e > OCC[0]) & (e < OCC[1])
    centre = lambda y: np.trapezoid(e[w] * y[w], e[w]) / np.trapezoid(y[w], e[w])     # noqa: E731
    tot = up + dn
    c = centre(tot)
    width = np.sqrt(np.trapezoid((e[w] - c) ** 2 * tot[w], e[w]) / np.trapezoid(tot[w], e[w]))
    nu, nd = np.trapezoid(up[o], e[o]), np.trapezoid(dn[o], e[o])
    return dict(eps_d=c, eps_up=centre(up), eps_dn=centre(dn), w_d=width, n_d=nu + nd, m_d=abs(nu - nd),
                n_files=len(names))


def descriptors():
    dirs = sorted(glob.glob(os.path.join(RUNS, "*", "pdos_scf_bare"))) + \
        [os.path.join(RUNS, s, "pdos_k4_bare") for s in ("Co-N3C_DV", "Co-N2OC_DV_NONC")]
    lw = pd.read_csv(D("pdos_lowdin_all.csv"))
    lw = lw[lw.role == "metal"].set_index("dir")
    rows = []
    for d in dirs:
        if not os.path.exists(os.path.join(d, "pdos_scf.tgz")):
            continue
        meta = json.load(open(os.path.join(d, "meta.json")))
        metal = meta["motif"].split("-")[0]
        key = os.path.relpath(d, RUNS)
        r = dict(motif=meta["motif"], metal=metal, dir=key, **dband(d, meta["imetal"], metal))
        if key in lw.index:
            r.update(pol_d=abs(lw.loc[key, "pol_d"]), q_M=lw.loc[key, "charge"])
        rows.append(r)
    return pd.DataFrame(rows)


def loo_rmse(X, y):
    """leave-one-out RMSE of OLS with intercept (hat-matrix shortcut)."""
    A = np.column_stack([np.ones(len(y)), X])
    H = A @ np.linalg.pinv(A)
    res = (y - H @ y) / (1 - np.clip(np.diag(H), None, 1 - 1e-9))
    return float(np.sqrt(np.mean(res ** 2)))


def main():
    x = descriptors()
    g = pd.read_csv(D("dgh_graphene.csv"))
    g = g[(g.state == "H_M") & g.site_ok][["motif", "dG_H", "mag_bare", "bare_ref"]]
    t = x.merge(g, on="motif", how="inner")
    t["abs_mag"] = t.mag_bare.abs()
    t.to_csv(D("dband_descriptors.csv"), index=False, float_format="%.4f")
    t = t.dropna(subset=["dG_H", "eps_d", "pol_d"])
    y = t.dG_H.values
    onehot = pd.get_dummies(t.metal, drop_first=True).values.astype(float)
    cols = lambda *c: t[list(c)].values                                # noqa: E731
    models = {
        "mean only": np.empty((len(y), 0)),
        "metal (one mean per element)": onehot,
        "eps_d": cols("eps_d"),
        "eps_up + eps_dn": cols("eps_up", "eps_dn"),
        "n_d": cols("n_d"),
        "|mag_bare|": cols("abs_mag"),
        "pol_d (Löwdin)": cols("pol_d"),
        "eps_d + n_d + |mag_bare|": cols("eps_d", "n_d", "abs_mag"),
        "eps_d + w_d + n_d + m_d + q_M": cols("eps_d", "w_d", "n_d", "m_d", "q_M"),
        "metal + eps_d": np.column_stack([onehot, cols("eps_d")]),
        "metal + eps_up + eps_dn": np.column_stack([onehot, cols("eps_up", "eps_dn")]),
        "metal + |mag_bare|": np.column_stack([onehot, cols("abs_mag")]),
        "metal + eps_d + n_d + |mag_bare|": np.column_stack([onehot, cols("eps_d", "n_d", "abs_mag")]),
    }
    res = [dict(model=k, n=len(y), k=X.shape[1], loo_rmse=loo_rmse(X, y)) for k, X in models.items()]
    # rank correlations: all sites, and within metal (each quantity minus its metal mean, metals with >= 3 sites)
    big = t.groupby("metal").motif.transform("size") >= 3
    w = t[big]
    dem = lambda c: w[c] - w.groupby("metal")[c].transform("mean")    # noqa: E731
    for c in ("eps_d", "eps_up", "eps_dn", "w_d", "n_d", "m_d", "abs_mag", "pol_d", "q_M"):
        r_all, p_all = spearmanr(t[c], t.dG_H)
        r_in, p_in = spearmanr(dem(c), dem("dG_H"))
        res.append(dict(model="spearman " + c, n=len(t), rho_all=r_all, p_all=p_all, n_within=len(w),
                        rho_within_metal=r_in, p_within=p_in))
    # per metal (>= 6 sites): fixed metal, varying first shell, the case not covered in the literature
    for m, s in t.groupby("metal"):
        if len(s) >= 6:
            for c in ("eps_d", "n_d", "abs_mag", "pol_d"):
                r, p = spearmanr(s[c], s.dG_H)
                res.append(dict(model="spearman %s, %s only" % (c, m), n=len(s), rho_all=r, p_all=p))
            for c in ("pol_d", "n_d"):           # within-metal LOO: one linear descriptor vs the metal's mean
                res.append(dict(model="%s only: %s" % (m, c), n=len(s), k=1, loo_rmse=loo_rmse(s[[c]].values, s.dG_H.values)))
            res.append(dict(model="%s only: mean" % m, n=len(s), k=0, loo_rmse=loo_rmse(np.empty((len(s), 0)), s.dG_H.values)))
    # without the d10 metals (Zn, Cu: full d shell, eps_d -7 / -2.7 eV, leverage points)
    s = t[~t.metal.isin(["Zn", "Cu"])]
    for k, c in (("eps_d", ["eps_d"]), ("eps_d + n_d + |mag_bare|", ["eps_d", "n_d", "abs_mag"])):
        res.append(dict(model="%s, no Zn/Cu" % k, n=len(s), k=len(c), loo_rmse=loo_rmse(s[c].values, s.dG_H.values)))
    res.append(dict(model="mean only, no Zn/Cu", n=len(s), k=0, loo_rmse=loo_rmse(np.empty((len(s), 0)), s.dG_H.values)))
    out = pd.DataFrame(res)
    out.to_csv(D("dband_test.csv"), index=False, float_format="%.3f")
    print("sites %d (metals: %s); dG_H sd %.3f eV" % (len(t), t.metal.value_counts().to_dict(), y.std()))
    print(out.to_string(index=False, float_format=lambda v: "%.3f" % v, na_rep=""))


if __name__ == "__main__":
    main()
