"""S2 of paper/stability_plan.md: donor loss, site -> site-N + 1/2 N2, for the two Co sites and their empty sites.

    python dft/s2_nloss.py inputs     # -> runs/graphene/<site>/nloss_<i>, runs/graphene/_ref/<site>_nloss_<i>,
                                      #    list in dft/stability_s2.txt
    python dft/s2_nloss.py stageb     # -> stage-B1 relaxations, list in dft/stability_s2b.txt
    python dft/s2_nloss.py analyse    # -> data/stability_s2_mu_n.csv, data/stability_s2_nloss.csv,
                                      #    data/stability_s2_dg.csv
    python dft/s2_nloss.py b1_inputs  # B1 round 2: N loss of the N4:DV reference sites -> dft/stability_b1_s2.txt
    python dft/s2_nloss.py b1_analyse # -> data/stability_b1_s2.csv, data/stability_b1_s2_dg.csv

Products: each N donor removed (atom index i, 0-based in the S0 structure): 3 N in Co-N3C:DV, 2 N in
Co-N2OC:DV:NONC, and the same N removed from the empty sites (does Co hold its N?). 10 structures.
Stage A (these inputs): the protocol of the `bare` runs that the site energies of the screen came from, i.e.
Gamma relaxation (forc 1e-3 Ry/bohr, conv_thr 1e-7) and then the 3x3x1 SCF at the relaxed geometry (submit.sh,
step.py scf; no gamma_only marker). Start: the S0 geometry (Co-N3C: accepted.extxyz) without the N atom; all
other settings from the S0 input (PBE-D3, GBRV, cell, fixed C anchor, starting moments). Screening:
dE_A = E_scf(site-N) + 1/2 E(N2) - E_scf(bare site), both sides on the same protocol.
Stage B (later, for products with dG within 0.5 eV of zero, which also need frequencies): relaxation at 3x3x1
with the S0 thresholds from the stage-A geometry (make_inputs.tighten), against the S0 energies. Step B1 (stageb) is
run for safety for the lowest-dG product of each Co site (user, 2026-12-05).

Analysis: dE_A per product; parent = bare-protocol SCF of the site (Co sites: <site>/bare/scf.out, the lowest spin
state: spin_bare_hs equal within 2e-6 Ry, nm 0.11-0.16 eV higher; empty sites: _ref/<site>/scf.out). ddE = dE_A(Co
site) - dE_A(empty site) for the same N: < 0 means Co makes this N easier to lose. dG = dE_A + dmu_N with
dmu_N = mu_N - 1/2 E(N2); N loss is favoured below dmu_N* = -dE_A. Conditions (data/stability_s2_mu_n.csv):
N2 route, dmu_N = 1/2 [G_N2(T, p) - E(N2)] (ideal gas, PBE-D3 frequencies); NH3/H2 route, mu_N = mu_NH3 - 3/2 mu_H2,
once with the PBE-D3 gases (dr G of N2 + 3 H2 -> 2 NH3 is 0.44 eV too negative, i.e. this mu_N ~0.22 eV too low)
and once from the JANAF dfG(NH3, T): dmu_N = 1/2 [G_N2(T, 1 bar) - E(N2)] + dfG(NH3) + kT ln p_NH3 - 3/2 kT ln p_H2.
Both routes keep the PBE-D3 E(N2) as reference (PBE overbinds N2). Checks: relaxation finished, Co coordination
(< 2.2 A) and displacement vs S0, largest displacement of any atom, total magnetization vs parent.
"""
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, EV, final
from make_inputs import ROOT, tight_run, tighten
from qe import MOMENT, PSEUDO
from s1_fd import KB, converged, structures, total_mag

GAMMA = (("forc_conv_thr", "1.0d-3"), ("etot_conv_thr", "1.0d-4"), ("conv_thr", "1.0d-7"))   # as the bare runs
RES_NLOSS = "NTASKS=16\nMEM=20G\nHOURS=6\n"   # bare runs: Gamma relax 23-35 min, 3x3x1 SCF 18-36 min at 16-24 cores
TEMPS_C = (800, 900, 1000, 1050)              # degC, pyrolysis window (recipes up to 1050 degC)
P_N2 = (1.0, 1e-2, 1e-4, 1e-6)                # bar: N2 atmosphere ... N2 traces in an Ar flow
P_NH3 = (1.0, 1e-2, 1e-4, 1e-6)               # bar
P_H2 = (1.0, 0.05)                            # bar: H2, Ar/5 % H2
CO_BOND = 2.2                                 # A


def without_atom(template, atoms, drop):
    """The S0 input as a stage-A input: S0 positions without atom `drop` (if_pos flags kept), Gamma, bare thresholds."""
    text = template
    for key, val in GAMMA:
        text, n = re.subn(r"(?m)^(\s*%s) = \S+$" % key, r"\g<1> = " + val, text)
        assert n == 1, key
    text = text.replace("  upscale = 10\n", "")
    text, n = re.subn(r"K_POINTS automatic\n\s*3 3 1 0 0 0\n", "K_POINTS gamma\n", text)
    assert n == 1, "K_POINTS"
    head, tail = text.split("ATOMIC_POSITIONS angstrom\n")
    old = tail.split("\n")
    assert len(atoms) == int(re.search(r"nat = (\d+)", head).group(1))
    lines = []
    for i, (o, a) in enumerate(zip(old[:len(atoms)], atoms)):
        el, flags = o.split()[0], o.split()[4:]
        assert el == a.symbol, (i, el, a.symbol)
        if i != drop:
            lines.append("  %s %.10f %.10f %.10f" % (el, *a.position) + ("  " + " ".join(flags) if flags else ""))
    head = re.sub(r"nat = \d+", "nat = %d" % (len(atoms) - 1), head)
    return head + "ATOMIC_POSITIONS angstrom\n" + "\n".join(lines + old[len(atoms):])


def products():
    """(system, S0 dir, S0 atoms, donors, removed index, run dir, parent scf.out) of the S2 structures."""
    for name, base, s0, atoms, idx in structures():
        donors = idx[1:] if atoms[idx[0]].symbol == "Co" else idx
        if os.path.basename(base) == "fd_bare":
            leaf, parent = "nloss", os.path.join(os.path.dirname(base), "bare", "scf.out")
        else:
            ref = os.path.basename(base)[:-len("_fd")]
            leaf, parent = ref + "_nloss", os.path.join(os.path.dirname(base), ref, "scf.out")
        for i in [d for d in donors if atoms[d].symbol == "N"]:
            yield name, s0, atoms, donors, i, os.path.join(os.path.dirname(base), "%s_%d" % (leaf, i)), parent


def inputs():
    runs = []
    for name, s0, atoms, donors, i, path, _ in products():
        template = open(os.path.join(s0, "relax.in")).read()
        if os.path.exists(os.path.join(path, "relax.in")):
            print("exists, kept", os.path.relpath(path, ROOT))
        else:
            os.makedirs(path)
            open(os.path.join(path, "relax.in"), "w").write(without_atom(template, atoms, i))
            open(os.path.join(path, "resources"), "w").write(RES_NLOSS)
            meta = {"system": name, "state": "nloss", "removed_atom": i, "removed_symbol": "N",
                    "donors_S0": donors, "stage": "S2 N loss, stage A (Gamma relax + 3x3x1 SCF, bare protocol)",
                    "start": "S0 geometry of " + os.path.relpath(s0, ROOT) +
                             (" (accepted.extxyz)" if os.path.exists(os.path.join(s0, "accepted.extxyz")) else "") +
                             " without atom %d (N)" % i}
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
            print("written", os.path.relpath(path, ROOT))
        runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s2.txt"), "w").write("\n".join(rel) + "\n")
    print("S2: %d run directories (dft/stability_s2.txt)" % len(rel))


# Stage B, run "for safety" by the user's request (2026-12-05) although no product came within 0.5 eV of zero: the
# lowest-dG product of each Co site (Co-N2OC N50: Co moves 1.16 A, ddE -0.29 eV; Co-N3C N40: lowest dE_A of its site)
STAGE_B = (("Co-N2OC_DV_NONC", 50), ("Co-N3C_DV", 40))
RES_STAGE_B = "NTASKS=24\nMEM=24G\nHOURS=6\n"   # as S0 (seff 13.5 GB); a timed-out relaxation restarts from its last geometry


def hs_start(text, motif):
    """The larger spin start of Block 4 (make_inputs.hs_moments): Co one muB above qe.MOMENT, 1 muB on N and O. Per
    species, so every N and O atom of the cell starts at 1 muB (as in the spin_bare_hs runs)."""
    species = re.search(r"ATOMIC_SPECIES\n((?:\s+\S+\s+\S+\s+\S+\n)+)", text).group(1).split("\n")
    species = [l.split()[0] for l in species if l.strip()]
    moments = {el: 1 for el in ("N", "O") if el in species}
    moments[motif.split("-")[0]] = MOMENT[motif.split("-")[0]] + 1
    lines = "".join("  starting_magnetization(%d) = %.3f\n" % (species.index(el) + 1, m / PSEUDO[el][2])
                    for el, m in moments.items())
    text, n = re.subn(r"(?m)^  starting_magnetization\(\d+\) = \S+\n", "", text)
    assert n >= 1
    return text.replace("  nspin = 2\n", "  nspin = 2\n" + lines), moments


def stageb():
    """Stage B, step B1: the stage-A product relaxed again at 3x3x1 with the S0 thresholds (make_inputs.tighten), from
    the scf.in of stage A (Gamma-relaxed geometry, fixed C anchor), once with the stage-A (S0) moments and once from
    the larger start (hs). -> <site>/nloss_<i>_tight, <site>/nloss_<i>_tight_hs; list in dft/stability_s2b.txt.
    Energies against the S0 energies (tight_bare). Frequencies (S1 protocol) and HSE06-D3 single points follow at the
    lower of the two geometries."""
    runs = []
    for site, i in STAGE_B:
        src = os.path.join(ROOT, "graphene", site, "nloss_%d" % i)
        assert converged(open(os.path.join(src, "scf.out")).read()), src
        base = tighten(open(os.path.join(src, "scf.in")).read(), "relax")
        meta0 = json.load(open(os.path.join(src, "meta.json")))
        for tag in ("", "_hs"):
            text, moments = (base, None) if not tag else hs_start(base, meta0["system"])
            meta = dict(meta0, state="nloss_tight" + tag,
                        stage="S2 N loss, stage B1 (3x3x1 relax, S0 thresholds; run for safety, user 2026-12-05)",
                        start="scf.in of %s (stage-A Gamma-relaxed geometry), %s" % (
                            os.path.relpath(src, ROOT), "starting moments %s muB" % moments if moments
                            else "stage-A (S0) starting moments"))
            path = src + "_tight" + tag
            print(("written" if tight_run(path, text, meta, RES_STAGE_B) else "exists, kept"),
                  os.path.relpath(path, ROOT))
            runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_s2b.txt"), "w").write("\n".join(rel) + "\n")
    print("S2 stage B1: %d run directories (dft/stability_s2b.txt)" % len(rel))


def scf(f):
    """(energy in eV, ASE units as bench.gas; total magnetization) of a converged pw.x output, else (nan, nan)."""
    if not os.path.exists(f) or not converged(open(f).read()):
        return np.nan, np.nan
    return final(os.path.dirname(f), os.path.basename(f)).get_potential_energy(), total_mag(open(f).read())


def mu_n():
    """dmu_N = mu_N - 1/2 E(N2) (eV) for the conditions of TEMPS_C, P_N2, P_NH3, P_H2; and E(N2)."""
    from bench import gas, janaf
    n2, _ = gas("N2", "pbe_d3")
    nh3, _ = gas("NH3", "pbe_d3")
    h2, _ = gas("H2", "pbe_d3")
    e_n2 = n2.potentialenergy
    jt = janaf("NH3")
    tj = sorted(T for T in jt if T > 0)
    dfg = [jt[T][5] / EV for T in tj]                 # dfG(NH3), kJ/mol -> eV, standard state 1 bar
    rows = []
    for tc in TEMPS_C:
        T = tc + 273.15
        g = lambda th, p: th.get_gibbs_energy(T, p * 1e5, verbose=False)
        for p in P_N2:
            rows.append({"T_C": tc, "route": "N2", "p_N2_bar": p, "dmu_N_eV": 0.5 * (g(n2, p) - e_n2)})
        for pa in P_NH3:
            for ph in P_H2:
                c = {"T_C": tc, "p_NH3_bar": pa, "p_H2_bar": ph}
                rows.append({**c, "route": "NH3/H2 PBE-D3", "dmu_N_eV": g(nh3, pa) - 1.5 * g(h2, ph) - 0.5 * e_n2})
                rows.append({**c, "route": "NH3/H2 JANAF", "dmu_N_eV": 0.5 * (g(n2, 1.0) - e_n2) + np.interp(T, tj, dfg)
                             + KB * T * (np.log(pa) - 1.5 * np.log(ph))})
    return rows, e_n2


def analyse():
    import pandas as pd
    from ase.geometry import find_mic
    rows, e_n2 = mu_n()
    cond = pd.DataFrame(rows, columns=["T_C", "route", "p_N2_bar", "p_NH3_bar", "p_H2_bar", "dmu_N_eV"])
    cond.to_csv(os.path.join(DATA, "stability_s2_mu_n.csv"), index=False, float_format="%.5g")
    out = []
    for name, s0, atoms, donors, i, path, parent in products():
        e_par, m_par = scf(parent)
        e, m = scf(os.path.join(path, "scf.out"))
        relax = os.path.join(path, "relax.out")
        r = {"system": name, "removed_atom": i, "run": os.path.relpath(path, ROOT),
             "relax_done": os.path.exists(relax) and "End final coordinates" in open(relax).read(),
             "E_parent_eV": e_par, "mag_parent_muB": m_par, "E_eV": e, "mag_muB": m,
             "dE_A_eV": e + 0.5 * e_n2 - e_par}
        r["dmu_N_star_eV"] = -r["dE_A_eV"]
        if r["relax_done"]:
            prod, ref = final(path), atoms.copy()
            del ref[i]
            d = np.linalg.norm(find_mic(prod.positions - ref.positions, prod.cell, prod.pbc)[0], axis=1)
            r["max_disp_A"] = d.max()
            if "Co" in prod.get_chemical_symbols():
                co = prod.get_chemical_symbols().index("Co")
                dist = prod.get_distances(co, range(len(prod)), mic=True)
                near = [k for k in np.argsort(dist)[1:] if dist[k] < CO_BOND]
                r["Co_disp_A"] = d[co]
                r["Co_neighbours"] = " ".join("%s%.2f" % (prod[k].symbol, dist[k]) for k in near)
        out.append(r)
    df = pd.DataFrame(out)
    empty = {(row.removed_atom): row.dE_A_eV for row in df.itertuples() if row.system.startswith("site_")}
    pair = {"Co-N3C:DV": "site_N3C_DV", "Co-N2OC:DV:NONC": "site_N2OC_DV_NONC"}
    df["ddE_vs_empty_eV"] = [row.dE_A_eV - df[(df.system == pair[row.system]) & (df.removed_atom == row.removed_atom)]
                             .dE_A_eV.iloc[0] if row.system in pair else np.nan for row in df.itertuples()]
    df.to_csv(os.path.join(DATA, "stability_s2_nloss.csv"), index=False, float_format="%.5f")
    done = df[np.isfinite(df.dE_A_eV)]
    print("S2: %d of %d products with dE_A (missing: %s)" % (len(done), len(df), ", ".join(
        "%s/%d" % (s, k) for s, k in df[~np.isfinite(df.dE_A_eV)][["system", "removed_atom"]].values) or "none"))
    dg = done[["system", "removed_atom", "dE_A_eV"]].merge(cond, how="cross")
    dg["dG_eV"] = dg.dE_A_eV + dg.dmu_N_eV
    dg.to_csv(os.path.join(DATA, "stability_s2_dg.csv"), index=False, float_format="%.5g")
    head = cond[(cond.T_C == 1000) & ((cond.route == "N2") & cond.p_N2_bar.isin([1.0, 1e-6]) |
                                      (cond.route == "NH3/H2 JANAF") & (cond.p_NH3_bar == 1e-6) & (cond.p_H2_bar == 0.05))]
    print("dmu_N at 1000 degC (eV): " + ", ".join("%s %s %.3f" % (c.route, "p_N2 %g" % c.p_N2_bar if c.route == "N2" else
                                                               "p_NH3 %g p_H2 %g" % (c.p_NH3_bar, c.p_H2_bar), c.dmu_N_eV)
                                                 for c in head.itertuples()))
    if len(done):
        print(done[["system", "removed_atom", "dE_A_eV", "ddE_vs_empty_eV", "max_disp_A", "Co_disp_A",
                    "Co_neighbours", "mag_parent_muB", "mag_muB"]].to_string(index=False, float_format="%.3f"))
    print("written data/stability_s2_mu_n.csv, stability_s2_nloss.csv, stability_s2_dg.csv")

# ------------------------------------------------------------------ B1 round 2 (12-13): N loss on the N4:DV sites
# paper/stability_plan.md § B1: the same stage-A N loss for the reference sites with known fate (Co, Fe survive; Zn,
# Cu fail) and their shared empty site. The 4 N of N4:DV are equivalent (M-N equal to 1 mA in all four S0
# structures), so one product per site: the N of lowest index. Zn-N4 and the empty site are closed shell at S0
# (nspin 1, make_inputs.closed_shell); without one N they have an odd electron count, so their products get nspin 2
# with the starting moments of their bare inputs (N 0.2, Zn 0.05; the bare protocol of the parents).
B1_SITES = ("Co-N4_DV", "Fe-N4_DV", "Zn-N4_DV", "Cu-N4_DV")
B1_EMPTY = "site_N4_DV"
B1_SPIN = {"N": 0.2, "Zn": 0.05}             # starting_magnetization (fraction) for the closed-shell templates


def b1_products():
    """(system, S0 dir, S0 atoms, donors, removed index, run dir, parent scf.out) of the B1 N-loss structures."""
    g = os.path.join(ROOT, "graphene")
    empty_dir = os.path.join(g, "_ref", B1_EMPTY + "_tight")
    empty = final(empty_dir)
    out, sets = [], set()
    for d in B1_SITES:
        s0 = os.path.join(g, d, "tight_bare")
        atoms = final(s0)
        m = len(atoms) - 1
        assert atoms.get_chemical_symbols()[:-1] == empty.get_chemical_symbols(), d
        dist = atoms.get_distances(m, range(m), mic=True)
        donors = sorted(int(i) for i in np.argsort(dist)[:4])
        assert all(atoms[i].symbol == "N" for i in donors) and np.ptp(dist[donors]) < 0.01, d
        sets.add(tuple(donors))
        out.append((d.replace("_", ":"), s0, atoms, donors, donors[0], os.path.join(g, d, "nloss_%d" % donors[0]),
                    os.path.join(g, d, "bare", "scf.out")))
    assert len(sets) == 1, "donor indices differ between the N4 sites"
    donors = list(sets.pop())
    out.append((B1_EMPTY, empty_dir, empty, donors, donors[0],
                os.path.join(g, "_ref", "%s_nloss_%d" % (B1_EMPTY, donors[0])), os.path.join(g, "_ref", B1_EMPTY, "scf.out")))
    return out


def spin_on(text):
    """nspin 2 for a closed-shell S0 template (B1_SPIN per species), after the degauss line."""
    if re.search(r"(?m)^\s*nspin = 2", text):
        return text
    species = re.search(r"ATOMIC_SPECIES\n((?:\s+\S+\s+\S+\s+\S+\n)+)", text).group(1).split("\n")
    species = [l.split()[0] for l in species if l.strip()]
    lines = "  nspin = 2\n" + "".join("  starting_magnetization(%d) = %.3f\n" % (species.index(el) + 1, v)
                                      for el, v in B1_SPIN.items() if el in species)
    text, n = re.subn(r"(?m)^(\s*degauss = \S+\n)", r"\g<1>" + lines.replace("\\", "\\\\"), text)
    assert n == 1
    return text


def b1_inputs():
    """-> runs/graphene/<M>-N4_DV/nloss_<i>, runs/graphene/_ref/site_N4_DV_nloss_<i>, list in dft/stability_b1_s2.txt."""
    runs = []
    for name, s0, atoms, donors, i, path, parent in b1_products():
        assert converged(open(parent).read()), parent
        if os.path.exists(os.path.join(path, "relax.in")):
            print("exists, kept", os.path.relpath(path, ROOT))
        else:
            os.makedirs(path)
            text = spin_on(without_atom(open(os.path.join(s0, "relax.in")).read(), atoms, i))
            open(os.path.join(path, "relax.in"), "w").write(text)
            open(os.path.join(path, "resources"), "w").write(RES_NLOSS)
            meta = {"system": name, "state": "nloss", "removed_atom": i, "removed_symbol": "N", "donors_S0": donors,
                    "stage": "B1 round 2: S2 N loss, stage A (Gamma relax + 3x3x1 SCF, bare protocol)",
                    "start": "S0 geometry of %s without atom %d (N)%s" % (
                        os.path.relpath(s0, ROOT), i, "; nspin 2 added (closed-shell S0)" if "nspin" not in
                        open(os.path.join(s0, "relax.in")).read() else "")}
            json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
            print("written", os.path.relpath(path, ROOT))
        runs.append(path)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "stability_b1_s2.txt"), "w").write("\n".join(rel) + "\n")
    print("B1 S2: %d run directories (dft/stability_b1_s2.txt)" % len(rel))


def b1_analyse():
    """dE_A, ddE vs the empty site and dG(T, mu_N) of the B1 products -> data/stability_b1_s2.csv,
    data/stability_b1_s2_dg.csv (same conditions as S2)."""
    import pandas as pd
    rows, e_n2 = mu_n()
    cond = pd.DataFrame(rows, columns=["T_C", "route", "p_N2_bar", "p_NH3_bar", "p_H2_bar", "dmu_N_eV"])
    out = []
    for name, s0, atoms, donors, i, path, parent in b1_products():
        e_par, m_par = scf(parent)
        e, m = scf(os.path.join(path, "scf.out"))
        out.append({"system": name, "removed_atom": i, "run": os.path.relpath(path, ROOT), "E_parent_eV": e_par,
                    "mag_parent_muB": m_par, "E_eV": e, "mag_muB": m, "dE_A_eV": e + 0.5 * e_n2 - e_par})
    df = pd.DataFrame(out)
    df["ddE_vs_empty_eV"] = df.dE_A_eV - float(df[df.system == B1_EMPTY].dE_A_eV.iloc[0])
    df.to_csv(os.path.join(DATA, "stability_b1_s2.csv"), index=False, float_format="%.5f")
    dg = df[np.isfinite(df.dE_A_eV)][["system", "removed_atom", "dE_A_eV"]].merge(cond, how="cross")
    dg["dG_eV"] = dg.dE_A_eV + dg.dmu_N_eV
    dg.to_csv(os.path.join(DATA, "stability_b1_s2_dg.csv"), index=False, float_format="%.5g")
    print(df[["system", "dE_A_eV", "ddE_vs_empty_eV", "mag_parent_muB", "mag_muB"]].to_string(
        index=False, float_format="%.3f"))
    print("lowest dG per site:", ", ".join("%s %.2f eV" % (s, g.dG_eV.min()) for s, g in dg.groupby("system")))
    print("written data/stability_b1_s2.csv, stability_b1_s2_dg.csv")


E_SETTLE = 1e-3   # eV: energy change over the last 5 BFGS steps below which a max_seconds-stopped relaxation counts


def stageb_analyse():
    """Step B1: dE_B1 = E(product, 3x3x1 relax with S0 thresholds) + 1/2 E(N2) - E_S0(site, tight_bare), the same
    protocol on both sides; compared with dE_A (stage A). A relaxation stopped by max_seconds is used if its energy
    has settled (last 5 steps < E_SETTLE); its forces are reported. dG_B1 = dE_B1 + dmu_N over the conditions of
    data/stability_s2_mu_n.csv (minimum per route). -> data/stability_s2b.csv."""
    import pandas as pd
    from ase.geometry import find_mic
    from ase.units import Bohr, Ry
    _, e_n2 = mu_n()
    sites = {os.path.basename(os.path.dirname(s0)): (name, atoms) for name, _, s0, atoms, _ in structures()
             if not name.startswith("site_")}
    a = pd.read_csv(os.path.join(DATA, "stability_s2_nloss.csv"))
    cond = pd.read_csv(os.path.join(DATA, "stability_s2_mu_n.csv"))
    out = []
    for site, i in STAGE_B:
        name, s0 = sites[site]
        ra = a[(a.system == name) & (a.removed_atom == i)].iloc[0]
        for tag in ("", "_hs"):
            path = os.path.join(ROOT, "graphene", site, "nloss_%d_tight%s" % (i, tag))
            text = open(os.path.join(path, "relax.out")).read()
            ery = [float(x) for x in re.findall(r"^!\s+total energy\s+=\s+(-?\d+\.\d+) Ry", text, re.M)]
            prod = final(path)
            e = prod.get_potential_energy()
            ref = s0.copy()
            del ref[i]
            d = np.linalg.norm(find_mic(prod.positions - ref.positions, prod.cell, prod.pbc)[0], axis=1)
            co = prod.get_chemical_symbols().index("Co")
            dist = prod.get_distances(co, range(len(prod)), mic=True)
            r = {"system": name, "removed_atom": i, "start": "hs" if tag else "S0 moments",
                 "run": os.path.relpath(path, ROOT), "relax_done": "End final coordinates" in text,
                 "stopped_max_seconds": "Maximum CPU time exceeded" in text, "n_steps": len(ery),
                 "dE_last5_meV": 1000 * Ry * (ery[-1] - ery[-6]) if len(ery) > 5 else np.nan,
                 "total_force_Ry_bohr": float(re.findall(r"Total force =\s+(\d+\.\d+)", text)[-1]),
                 "max_force_Ry_bohr": np.abs(prod.get_forces()).max() / (Ry / Bohr),
                 "mag_muB": total_mag(text), "mag_stageA_muB": ra.mag_muB,
                 "E_eV": e, "E_S0_eV": s0.get_potential_energy(),
                 "dE_B1_eV": e + 0.5 * e_n2 - s0.get_potential_energy(), "dE_A_eV": ra.dE_A_eV,
                 "dE_relax_product_meV": 1000 * (e - ra.E_eV),
                 "dE_parent_S0_vs_bare_meV": 1000 * (s0.get_potential_energy() - ra.E_parent_eV),
                 "Co_disp_vs_S0_A": d[co], "max_disp_vs_S0_A": d.max(),
                 "Co_neighbours": " ".join("%s%.2f" % (prod[k].symbol, dist[k]) for k in np.argsort(dist)[1:]
                                           if dist[k] < CO_BOND)}
            r["usable"] = r["relax_done"] or abs(r["dE_last5_meV"]) < 1000 * E_SETTLE
            r["dB1_minus_A_eV"] = r["dE_B1_eV"] - r["dE_A_eV"]
            for route, g in cond.groupby("route"):
                k = g.dmu_N_eV.idxmin()
                r["dG_min_%s_eV" % route.replace("/", "_").replace(" ", "_")] = r["dE_B1_eV"] + g.dmu_N_eV[k]
            out.append(r)
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(DATA, "stability_s2b.csv"), index=False, float_format="%.5f")
    print(df.drop(columns=["run", "E_eV", "E_S0_eV", "Co_neighbours"]).T.to_string(float_format=lambda x: "%.4f" % x))
    print("Co neighbours:", "; ".join("%s/%s: %s" % (r.system, r.start, r.Co_neighbours) for r in df.itertuples()))
    print("written data/stability_s2b.csv")


if __name__ == "__main__":
    {"inputs": inputs, "stageb": stageb, "analyse": analyse,
     "stageb_analyse": stageb_analyse, "b1_inputs": b1_inputs, "b1_analyse": b1_analyse}[sys.argv[1] if len(sys.argv) > 1 else "inputs"]()
