"""Stage-1 first-shell test with MACE v2 (runs on Curta, one GPU).

    python run_test.py --model GrapheneSAC_v2_run-42.model --data dft_states.extxyz --out results
    python run_test.py --smoke --data dft_states.extxyz --out smoke   # logic check, Lennard-Jones stand-in

Part A, validation: MACE v2 on the DFT states of Co-N3C and Co-N2OC (bare, H_M, Hdonor_*, CH_HM, H2 from
prepare_test.py). Single point at the DFT geometry (energy, force error, residual force), then a MACE relaxation
from it (RMSD, where each H ends up). Compared with DFT: same-composition isomer energies E(Hdonor_X) - E(H_M),
which need no H2 reference, and dG_H(H_M), dG(CH_HM).

Part B, H enumeration on the first shell of the MACE-relaxed bare site: H sites on Co (both faces), on each donor
(both faces, tilted outward as in the DFT Hdonor states) and on the graphene C bonded to a donor (top face).
All combinations up to --nfull H, then for n > nfull only extensions of the --keep lowest states of n-1 (not
exhaustive; a pilot). Each structure relaxed with BFGS. States are deduplicated by where the H end up.

Grand-canonical weights at 300 K, H from H+ + e- (CHE): dG(state, U) = E - E_bare - n eps_H + n (0.24 + U), U vs RHE.
eps_H two ways: "anchored" makes MACE dG_H(H_M) equal the DFT value (no MACE H2 needed, assumes a constant per-H
error); "mace_h2" uses the MACE energy of H2. States where H2 formed or an H left the site are left out of the
average and counted.

Outputs in --out: partA_states.csv, partA_relative.csv, partB_<motif>.csv (every relaxation, written as it
finishes), partB_<motif>_weights.csv, partB_<motif>_lowest.extxyz (lowest 5 states per n, for DFT single points),
summary.txt.
"""
import argparse
import csv
import itertools
import os
import time

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.geometry import find_mic
from ase.io import read, write
from ase.optimize import BFGS

KT = 8.617333e-5 * 300.0          # eV
DG_CORR = 0.24                     # eV per H, as in dft/analyse.py
U_LIST = [0.0, -0.1, -0.2, -0.3, -0.4]
LOG = []


def say(*x):
    s = " ".join(str(v) for v in x)
    print(s, flush=True)
    LOG.append(s)


def ints(x):
    if isinstance(x, str):
        return [int(v) for v in x.split()]
    return [int(v) for v in np.atleast_1d(x)]


def get_calc(args):
    if args.smoke:
        from ase.calculators.lj import LennardJones
        return LennardJones(sigma=1.2, epsilon=0.005, rc=3.0)
    import torch
    if not hasattr(torch.compiler, "is_compiling"):      # mace-torch 0.3.16 expects torch >= 2.3; Curta CUDA module: 2.1.2
        torch.compiler.is_compiling = torch._dynamo.is_compiling
    from mace.calculators import MACECalculator
    return MACECalculator(model_paths=args.model, device=args.device, default_dtype="float32")


def fmax_of(a):
    return float(np.sqrt((a.get_forces() ** 2).sum(1)).max())    # constrained atoms give zero force


def relax(a, calc, fixed, args):
    a = a.copy()
    a.calc = calc
    if fixed:
        a.set_constraint(FixAtoms(indices=fixed))
    opt = BFGS(a, logfile=None)
    opt.run(fmax=args.fmax, steps=args.steps)
    return a, float(a.get_potential_energy()), fmax_of(a), opt.nsteps


def h_labels(a):
    """Where each H sits: nearest heavy atom + face (z above/below it), 'H2' or 'gone'."""
    sy = np.array(a.get_chemical_symbols())
    ih = np.where(sy == "H")[0]
    heavy = np.where(sy != "H")[0]
    if len(heavy) == 0:                      # H2 reference
        return ["H"] * len(ih), ""
    out, flag = [], ""
    for h in ih:
        dh = a.get_distances(h, [j for j in ih if j != h], mic=True) if len(ih) > 1 else np.array([9.0])
        if dh.min() < 0.9:
            flag = "H2"
        d = a.get_distances(h, heavy, mic=True)
        j = heavy[d.argmin()]
        if d.min() > 2.0:
            flag = flag or "gone"
        face = "+" if a.positions[h, 2] >= a.positions[j, 2] else "-"
        out.append("%s%d%s" % (sy[j], j, face))
    return sorted(out), flag


def rmsd(a, b):
    d, _ = find_mic(a.positions - b.positions, a.cell, a.pbc)
    return float(np.sqrt((d ** 2).sum(1).mean()))


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- Part A
def part_a(frames, calc, args):
    rows, rel = [], {}
    for a in frames:
        m, s = a.info["motif"], a.info["state"]
        fixed = ints(a.info.get("fixed", ""))
        free = np.ones(len(a), bool)
        free[fixed] = False
        b = a.copy()
        b.calc = calc
        e_sp = float(b.get_potential_energy())
        f = b.get_forces()
        df = (f - a.arrays["forces_dft"])[free]
        t = time.time()
        r, e_r, fm, nst = relax(a, calc, fixed, args)
        lab, flag = h_labels(r)
        rel[(m, s)] = (r, e_r)
        rows.append(dict(motif=m, state=s, natoms=len(a), E_dft=a.info["E_dft"], E_mace_sp=e_sp, E_mace_relax=e_r,
                         dE_relax=e_r - e_sp, force_rmse_vs_dft=float(np.sqrt((df ** 2).mean())),
                         fmax_mace_at_dft_geom=float(np.sqrt((f[free] ** 2).sum(1)).max()),
                         rmsd_relax=rmsd(r, a), fmax_end=fm, steps=nst, H_after_relax=" ".join(lab), flag=flag,
                         seconds=round(time.time() - t, 1)))
        say("A %-16s %-10s Esp-Edft %+10.3f  F_rmse %.3f  Fmax(DFT geom) %.3f  RMSD %.3f  H: %s %s" % (
            m, s, e_sp - a.info["E_dft"], rows[-1]["force_rmse_vs_dft"], rows[-1]["fmax_mace_at_dft_geom"],
            rows[-1]["rmsd_relax"], " ".join(lab), flag))
    write_csv(os.path.join(args.out, "partA_states.csv"), rows)

    # relative energies, DFT vs MACE at the DFT geometry vs MACE relaxed
    by = {(r["motif"], r["state"]): r for r in rows}
    h2 = by.get(("H2", "H2"))
    comp = []
    for m in sorted({r["motif"] for r in rows if r["motif"] != "H2"}):
        def g(state, key):
            return by[(m, state)][key] if (m, state) in by else None
        for s in sorted(st for (mm, st) in by if mm == m and st.startswith("Hdonor")):
            if g("H_M", "E_dft") is None:
                continue
            comp.append(dict(motif=m, quantity="E(%s)-E(H_M)" % s,
                             dft=g(s, "E_dft") - g("H_M", "E_dft"),
                             mace_sp=g(s, "E_mace_sp") - g("H_M", "E_mace_sp"),
                             mace_relax=g(s, "E_mace_relax") - g("H_M", "E_mace_relax")))
        for s, n in (("H_M", 1), ("CH_HM", 2)):
            if g(s, "E_dft") is None or g("bare", "E_dft") is None or h2 is None:
                continue
            q = {k: g(s, k) - g("bare", k) - n / 2 * h2[k] + n * DG_CORR
                 for k in ("E_dft", "E_mace_sp", "E_mace_relax")}
            comp.append(dict(motif=m, quantity="dG(%s), %d H" % (s, n), dft=q["E_dft"], mace_sp=q["E_mace_sp"],
                             mace_relax=q["E_mace_relax"]))
    for c in comp:
        c["err_sp"] = c["mace_sp"] - c["dft"]
        c["err_relax"] = c["mace_relax"] - c["dft"]
        say("A %-16s %-26s DFT %+6.3f  MACE@DFT %+6.3f  MACE relaxed %+6.3f eV" % (
            c["motif"], c["quantity"], c["dft"], c["mace_sp"], c["mace_relax"]))
    write_csv(os.path.join(args.out, "partA_relative.csv"), comp)
    return by, rel


# ---------------------------------------------------------------- Part B
def h_sites(bare, im, donors):
    pos, sy = bare.positions, bare.get_chemical_symbols()
    pm = pos[im]
    sites = [("M+", pm + [0, 0, 1.45]), ("M-", pm - [0, 0, 1.45])]
    for d in donors:
        v, _ = find_mic(pos[d] - pm, bare.cell, bare.pbc)
        v[2] = 0.0
        v /= np.linalg.norm(v)
        for sgn, tag in ((1, "+"), (-1, "-")):
            sites.append(("%s%d%s" % (sy[d], d, tag), pos[d] + 0.6 * v + [0, 0, sgn * 0.9]))
    nb = set()
    for d in donors:
        dist = bare.get_distances(d, range(len(bare)), mic=True)
        nb |= {int(j) for j in np.where(dist < 1.75)[0] if j not in donors and j not in (im, d) and sy[j] == "C"}
    for j in sorted(nb):
        sites.append(("C%d+" % j, pos[j] + [0, 0, 1.10]))
    return sites


def too_close(sites, combo):
    p = np.array([sites[i][1] for i in combo])
    if len(p) < 2:
        return False
    d = np.linalg.norm(p[:, None] - p[None], axis=-1) + 9 * np.eye(len(p))
    return d.min() < 1.0


def part_b(motif, bare, e_bare, im, donors, fixed, calc, args, eps):
    sites = h_sites(bare, im, donors)
    say("B %s: %d H sites: %s" % (motif, len(sites), " ".join(s[0] for s in sites)))
    tag = motif.replace(":", "_")
    path = os.path.join(args.out, "partB_%s.csv" % tag)
    f = open(path, "w", newline="")
    w = csv.writer(f)
    w.writerow(["n", "start", "final", "E", "fmax", "steps", "flag", "seconds"])
    done, structs = {}, {}
    t0 = time.time()
    stop = False
    for n in range(1, args.nmax + 1):
        if n <= args.nfull:
            combos = list(itertools.combinations(range(len(sites)), n))
        else:
            prev = sorted((v for v in done.values() if v["n"] == n - 1 and not v["flag"]), key=lambda v: v["E"])
            base, seen = [], set()
            for v in prev:                       # one start per distinct final state
                if v["final"] not in seen:
                    seen.add(v["final"])
                    base.append(v["combo"])
                if len(base) == args.keep:
                    break
            combos = sorted({tuple(sorted(c + (k,))) for c in base for k in range(len(sites)) if k not in c})
        combos = [c for c in combos if c not in done and not too_close(sites, c)]
        say("B %s n=%d: %d starts" % (motif, n, len(combos)))
        for c in combos:
            if time.time() - t0 > args.budget:
                say("B %s: time budget reached at n=%d" % (motif, n))
                stop = True
                break
            a = bare.copy() + Atoms("H%d" % n, positions=[sites[i][1] for i in c], cell=bare.cell, pbc=bare.pbc)
            t = time.time()
            r, e, fm, nst = relax(a, calc, fixed, args)
            lab, flag = h_labels(r)
            if fm > args.fmax:
                flag = flag or "unconverged"
            final = " ".join(lab)
            done[c] = dict(n=n, combo=c, final=final, E=e, flag=flag)
            key = (n, final)
            if not flag and (key not in structs or e < structs[key][1]):
                structs[key] = (r, e)
            w.writerow([n, " ".join(sites[i][0] for i in c), final, "%.5f" % e, "%.4f" % fm, nst, flag,
                        "%.1f" % (time.time() - t)])
            f.flush()
        if stop:
            break
    f.close()
    nflag = sum(1 for v in done.values() if v["flag"])
    say("B %s: %d relaxations in %.0f s, %d flagged (H2/gone/unconverged), %d distinct states" % (
        motif, len(done), time.time() - t0, nflag, len(structs)))

    # grand-canonical weights over distinct states (bare included)
    states = [(0, "bare", e_bare, bare)] + [(n, fin, e, r) for (n, fin), (r, e) in structs.items()]
    wrows = []
    for var, e_h in eps.items():
        if e_h is None:
            continue
        for u in U_LIST:
            g = np.array([e - e_bare - n * e_h + n * (DG_CORR + u) for n, _, e, _ in states])
            p = np.exp(-(g - g.min()) / KT)
            p /= p.sum()
            nmean = float(sum(pi * s[0] for pi, s in zip(p, states)))
            order = np.argsort(-p)[:5]
            say("B %s %-8s U=%+.1f V: <n_H> = %.2f; top: %s" % (
                motif, var, u, nmean,
                "; ".join("%s (n=%d, dG %+.2f, p %.2f)" % (states[i][1], states[i][0], g[i], p[i]) for i in order)))
            for i in range(len(states)):
                wrows.append(dict(variant=var, U=u, n=states[i][0], state=states[i][1], dG=float(g[i]),
                                  p=float(p[i])))
    write_csv(os.path.join(args.out, "partB_%s_weights.csv" % tag), wrows)

    low = []
    for n in sorted({k[0] for k in structs}):
        for (nn, fin), (r, e) in sorted(((k, v) for k, v in structs.items() if k[0] == n), key=lambda kv: kv[1][1])[:5]:
            r = r.copy()
            r.set_constraint()
            r.calc = None
            r.info.update(motif=motif, n_H=n, H_sites=fin, E_mace=e)
            low.append(r)
    if low:
        write(os.path.join(args.out, "partB_%s_lowest.extxyz" % tag), low, format="extxyz")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--model", default="GrapheneSAC_v2_run-42.model")
    p.add_argument("--data", default="dft_states.extxyz")
    p.add_argument("--out", default="results")
    p.add_argument("--device", default="cuda")
    p.add_argument("--fmax", type=float, default=0.05)
    p.add_argument("--steps", type=int, default=400)
    p.add_argument("--nmax", type=int, default=4)
    p.add_argument("--nfull", type=int, default=2, help="exhaustive up to this many H")
    p.add_argument("--keep", type=int, default=20, help="states of n-1 extended for n > nfull")
    p.add_argument("--budget", type=float, default=5400, help="seconds per motif for Part B")
    p.add_argument("--motifs", default="Co-N3C:DV,Co-N2OC:DV:NONC")
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    if args.smoke:
        args.steps, args.nmax, args.nfull, args.keep, args.budget = 3, 3, 1, 2, 60
    os.makedirs(args.out, exist_ok=True)
    calc = get_calc(args)
    frames = read(args.data, index=":")
    by, rel = part_a(frames, calc, args)

    for motif in args.motifs.split(","):
        if (motif, "bare") not in rel:
            say("B %s: no bare state, skipped" % motif)
            continue
        bare, e_bare = rel[(motif, "bare")]
        bare = bare.copy()
        bare.calc = None
        fr = [a for a in frames if a.info["motif"] == motif][0]
        im, donors, fixed = int(fr.info["imetal"]), ints(fr.info["idonors"]), ints(fr.info.get("fixed", ""))
        eps = {"anchored": None, "mace_h2": None}
        if ("H2", "H2") in by:
            eps["mace_h2"] = by[("H2", "H2")]["E_mace_relax"] / 2
            if (motif, "H_M") in by:
                de_dft = by[(motif, "H_M")]["E_dft"] - by[(motif, "bare")]["E_dft"] - by[("H2", "H2")]["E_dft"] / 2
                eps["anchored"] = rel[(motif, "H_M")][1] - e_bare - de_dft
        say("B %s: eps_H anchored %s, MACE H2/2 %s" % (motif, eps["anchored"], eps["mace_h2"]))
        part_b(motif, bare, e_bare, im, donors, fixed, calc, args, eps)

    with open(os.path.join(args.out, "summary.txt"), "w") as f:
        f.write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
