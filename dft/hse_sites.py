"""HSE06-D3 site differences (paper/stability_plan.md, method of 2026-12-04: HSE06-D3 only where bulk Co does not
enter). HSE06-D3//PBE-D3 single points of the two Co sites and their empty sites at the S0 geometries, SG15 ONCV
80/320 Ry (bench.with_nc), Gamma only (K_POINTS gamma; the Gamma point of the 6x6 cell holds K), Fock q 1x1x1.

    python dft/hse_sites.py inputs    # -> runs/graphene/<site>/<TAG>[_m<100 M>], runs/graphene/_ref/<ref>_<TAG>,
                                      #    list in dft/stability_hse.txt (first line: the timing run, Co-N3C)
    python dft/hse_sites.py long      # -> Co-N3C_DV/hse_sg15c (48 h), list dft/stability_hse_long.txt
    python dft/hse_sites.py analyse   # -> data/stability_hse_sites.csv (per run) and data/stability_hse_ddef.csv

Quantity: ddE_f = E_f(Co-N3C:DV) - E_f(Co-N2OC:DV:NONC), E_f = E(Co site) - E(empty site) (- E_bulk, which cancels).
HSE estimate = ddE_f(PBE-D3, S0: GBRV 40/200 Ry, 3x3x1 k) + delta, delta = ddE_f(HSE06-D3) - ddE_f(PBE-D3), both
SG15, Gamma, same geometry. ddE_f(PBE-D3, SG15, Gamma) - ddE_f(S0) shows the pseudopotential + k effect.

One job per directory: relax.in = PBE-D3 SCF with tot_magnetization |m| (steers into a chosen spin state: Co-N3C has
two close PBE-D3 states, S1 fix 12-06), post.sh: pbe.in = free PBE-D3 SCF from that density (the PBE reference),
hse.in = free HSE06-D3 SCF from the pbe density. pw.x converges PBE (with the HSE06-D3 D3(BJ) parameters) before the
EXX loop; the HSE energy is the last '!!' line, after 'EXX self-consistency reached'. conv_thr 1e-8 Ry: EXX stops at
dexx < conv_thr. Co-N3C is also started from its second PBE-D3 state (|m| 1.17 muB, +85 meV at 3x3x1 k): spin-state
order at HSE06-D3; the lower HSE state enters ddE_f.
"""
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench import DATA, HSE_CONV, labels_of, with_hse, with_nc, with_structure, with_tot_mag, write
from make_inputs import ROOT
from s1_fd import structures, total_mag

ECUT = 80                                       # Ry, SG15 (R0 cutoff test, data/bench_nc.csv)
M_ALT = {"Co-N3C:DV": (1.17,)}                  # muB, other PBE-D3 states (s1_fd.BAD, fd_bare_1)
MAG_TOL = 0.10                                  # muB, free SCF vs the fixed-moment start (SG15/Gamma vs GBRV/3x3x1)
# Timing run 26986176 (12-08, dir hse_sg15, 40 GB): fixed-moment PBE 18 min (71 it), free PBE 5 min (|m| 0.63 -> 0.45),
# then OOM at the EXX setup: pw.x estimate for HSE > 41.2 GB total (PBE alone > 10.0 GB); EXX buffer ~31 GB
# (180 bands x 2 spins x 5.5e6 points x 16 B). Rerun with 80 GB (main nodes 95 / 192 GB) in new dirs (TAG), since a
# push skips the files already on Curta.
TAG = "hse_sg15b"
RES_HSE_SITE = "NTASKS=24\nMEM=80G\nHOURS=12\n"
POST_HSE_SITE = """# free PBE-D3 SCF from the fixed-moment density, then free HSE06-D3 SCF from the PBE density
nk=1; grep -q "nspin = 2" relax.in && nk=2
for f in pbe hse; do
    grep -q "JOB DONE" $f.out 2>/dev/null && continue
    mpirun pw.x -nk $nk -in $f.in > $f.out
done
grep -q "convergence has been achieved" pbe.out && grep -q "EXX self-consistency reached" hse.out \\
    && grep -q "JOB DONE" hse.out || exit 1
"""
# Longer Co-N3C run (plan 12-09, paper/stability_plan.md): in the 12 h runs the EXX loop slid (dexx up from step 16,
# energy falling ~1.5 meV/step, |m|abs 5.6 -> 4.9 muB). Same inputs as TAG, new dir, 48 h; pw.x max_seconds set from
# the time left before each run (the copied value, 20400 / 41999 s, stopped Co-N2OC early and exceeded the 12 h wall);
# pw.save copied to /scratch at the end so a later job can start from the HSE state.
TAG_LONG = {"Co-N3C:DV": "hse_sg15c"}
RES_HSE_LONG = "NTASKS=24\nMEM=80G\nHOURS=48\n"
POST_HSE_LONG = r"""# free PBE-D3 SCF from the fixed-moment density, then free HSE06-D3 SCF from the PBE density (long run)
nk=1; grep -q "nspin = 2" relax.in && nk=2
left() {    # seconds left in this job (squeue %L: [D-]HH:MM:SS, MM:SS)
    squeue -h -j $SLURM_JOB_ID -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1); if(n>2) s+=3600*$(n-2); if(n>3) s+=86400*$(n-3); print s}'
}
for f in pbe hse; do
    grep -q "JOB DONE" $f.out 2>/dev/null && continue
    s=$(( $(left) - 1800 )); [ $s -gt 600 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $s/" $f.in
    mpirun pw.x -nk $nk -in $f.in > $f.out
done
keep=/scratch/$USER/sac_hse/$(basename $(dirname $PWD))_$(basename $PWD)
mkdir -p $keep && cp -r $ESPRESSO_TMPDIR/pw.save $keep/ && du -sh $keep
grep -q "convergence has been achieved" pbe.out && grep -q "EXX self-consistency reached" hse.out \
    && grep -q "JOB DONE" hse.out || exit 1
"""
RY = 13.605691932782346                         # eV, ase.io.espresso units (as the S0 energies)


def run_dir(name, s0, m=None, tag=TAG):
    base = os.path.dirname(s0) if name.startswith("Co-") else re.sub(r"_tight$", "", s0)
    tag = tag + ("_m%03d" % round(100 * m) if m is not None else "")
    return os.path.join(base, tag) if name.startswith("Co-") else base + "_" + tag


def s0_mag(s0):
    return abs(total_mag(open(os.path.join(s0, "relax.out")).read()))


def gamma(text):
    text = re.sub(r"K_POINTS automatic\n.*\n", "K_POINTS gamma\n", text)
    return re.sub(r"(?m)^\s*tprnfor = .*\n", "", text)


def from_file(text):
    return text.replace("&ELECTRONS\n", "&ELECTRONS\n  startingpot = 'file'\n")


def conv(text, thr):
    return re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = " + thr, text)


def inputs():
    runs = []
    for name, base, s0, atoms, idx in structures():
        template = open(os.path.join(s0, "relax.in")).read()
        pbe = conv(gamma(with_nc(with_structure(template, atoms, labels_of(template)), ECUT)), HSE_CONV)
        hse = with_hse(pbe)
        for m in (None,) + M_ALT.get(name, ()):
            target = s0_mag(s0) if m is None else m
            path = run_dir(name, s0, m)
            meta = {"system": name, "start": "S0 geometry (%s), SG15 %d Ry, Gamma; tot_magnetization %.2f, then free "
                    "PBE-D3 and HSE06-D3" % (os.path.relpath(s0, ROOT), ECUT, target),
                    "target_mag": target, "stage": "HSE06-D3 site differences"}
            new = write(path, with_tot_mag(pbe, target), meta, resources=RES_HSE_SITE, post=POST_HSE_SITE,
                        files={"pbe.in": from_file(pbe), "hse.in": from_file(hse)})
            print("%-60s %s" % (os.path.relpath(path, ROOT), "written" if new else "exists, kept"))
            runs.append(path)
    first = [r for r in runs if r.endswith("Co-N3C_DV/" + TAG)]
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in first + [r for r in runs if r not in first]]
    open(os.path.join(os.path.dirname(ROOT), "stability_hse.txt"), "w").write("\n".join(rel) + "\n")
    print("%d run directories (dft/stability_hse.txt; first = timing run)" % len(rel))


def inputs_long():
    """Co-N3C long run: the same pbe.in / hse.in as TAG (checked against the TAG files), 48 h, list
    dft/stability_hse_long.txt."""
    runs = []
    for name, base, s0, atoms, idx in structures():
        if name not in TAG_LONG:
            continue
        template = open(os.path.join(s0, "relax.in")).read()
        pbe = conv(gamma(with_nc(with_structure(template, atoms, labels_of(template)), ECUT)), HSE_CONV)
        hse = with_hse(pbe)
        target = s0_mag(s0)
        files = {"relax.in": with_tot_mag(pbe, target), "pbe.in": from_file(pbe), "hse.in": from_file(hse)}
        old = run_dir(name, s0)
        for f, txt in files.items():     # identical to the 12 h run apart from max_seconds
            strip = lambda t: re.sub(r"max_seconds = \d+", "", t)
            assert strip(txt) == strip(open(os.path.join(old, f)).read()), "%s differs from %s" % (f, old)
        path = run_dir(name, s0, tag=TAG_LONG[name])
        meta = {"system": name, "start": "as %s (S0 geometry, SG15 %d Ry, Gamma; tot_magnetization %.2f, then free "
                "PBE-D3 and HSE06-D3), 48 h" % (os.path.relpath(old, ROOT), ECUT, target),
                "target_mag": target, "stage": "HSE06-D3 site differences, long Co-N3C run"}
        new = write(path, files["relax.in"], meta, resources=RES_HSE_LONG, post=POST_HSE_LONG,
                    files={"pbe.in": files["pbe.in"], "hse.in": files["hse.in"]})
        print("%-60s %s" % (os.path.relpath(path, ROOT), "written" if new else "exists, kept"))
        runs.append(os.path.relpath(path, os.path.dirname(ROOT)))
    open(os.path.join(os.path.dirname(ROOT), "stability_hse_long.txt"), "w").write("\n".join(runs) + "\n")


def energy(text, mark):
    """Last '!' (PBE) or '!!' (EXX final) total energy in eV."""
    e = re.findall(r"(?m)^%s\s+total energy\s+=\s+(-?\d+\.\d+) Ry" % re.escape(mark), text)
    return float(e[-1]) * RY if e else np.nan


def wall(text):
    t = re.findall(r"PWSCF\s+:.*CPU\s+(.*) WALL", text)
    if not t:
        return np.nan
    h = re.search(r"(\d+)h", t[-1]); mi = re.search(r"(\d+)m", t[-1]); s = re.search(r"([\d.]+)s", t[-1])
    return (int(h.group(1)) if h else 0) + (int(mi.group(1)) if mi else 0) / 60 + (float(s.group(1)) if s else 0) / 3600


def exx_last(txt):
    """Last EXX outer step of an hse.out: (total energy eV, dexx Ry, absolute magnetization muB); nan if none.
    Used for runs stopped before 'EXX self-consistency reached' (max_seconds or wall time), flagged provisional."""
    e = d = am = np.nan
    for line in txt.splitlines():
        if "absolute magnetization" in line:
            am = float(line.split()[3])
        elif re.match(r"^\s+total energy\s+=", line):
            e = float(line.split()[3]) * RY
        elif "est. exchange err (dexx)" in line:
            d, last = float(line.split()[-2]), (e, float(line.split()[-2]), am)
    return last if not np.isnan(d) else (np.nan, np.nan, np.nan)


def analyse():
    import pandas as pd
    rows = []
    for name, base, s0, atoms, idx in structures():
        for m, path in ([(None, run_dir(name, s0)), *[(m, run_dir(name, s0, m)) for m in M_ALT.get(name, ())]] +
                        ([(None, run_dir(name, s0, tag=TAG_LONG[name]))] if name in TAG_LONG else [])):
            if not os.path.exists(os.path.join(path, "relax.out")):     # not run (or not pulled) yet
                continue
            target = s0_mag(s0) if m is None else m
            out = {f: open(os.path.join(path, f + ".out")).read() if os.path.exists(os.path.join(path, f + ".out"))
                   else "" for f in ("relax", "pbe", "hse")}
            ok_pbe = "convergence has been achieved" in out["pbe"] and "JOB DONE" in out["pbe"]
            ok_hse = "EXX self-consistency reached" in out["hse"] and "JOB DONE" in out["hse"]
            m_pbe, m_hse = abs(total_mag(out["pbe"])), abs(total_mag(out["hse"]))
            e_last, dexx, am_hse = exx_last(out["hse"])
            flag = []
            if ok_pbe and abs(m_pbe - target) > MAG_TOL:
                flag.append("free PBE left the start state")
            if ok_hse and abs(m_hse - m_pbe) > MAG_TOL:
                flag.append("HSE moment differs from PBE")
            rows.append({"system": name, "run": os.path.relpath(path, ROOT), "target_mag": target,
                         "E_S0_eV": atoms.get_potential_energy(),
                         "E_pbe_eV": energy(out["pbe"], "!") if ok_pbe else np.nan, "mag_pbe": m_pbe,
                         "E_hse_eV": energy(out["hse"], "!!") if ok_hse else np.nan, "mag_hse": m_hse,
                         "E_hse_last_eV": e_last, "dexx_last_Ry": dexx, "absmag_hse": am_hse,
                         "exx_converged": ok_hse,
                         "exx_steps": len(re.findall(r"est\. exchange err", out["hse"])),
                         "wall_h_fixed": wall(out["relax"]), "wall_h_pbe": wall(out["pbe"]),
                         "wall_h_hse": wall(out["hse"]), "flag": "; ".join(flag)})
    df = pd.DataFrame(rows)
    df["E_hse_minus_pbe_eV"] = df.E_hse_eV - df.E_pbe_eV
    df.to_csv(os.path.join(DATA, "stability_hse_sites.csv"), index=False, float_format="%.5f")
    print(df[["run", "target_mag", "mag_pbe", "mag_hse", "absmag_hse", "E_hse_minus_pbe_eV", "exx_steps",
              "dexx_last_Ry", "wall_h_hse", "flag"]].to_string(index=False))
    # unconverged EXX: last outer-step energy, flagged provisional in the ddE_f table
    prov = df.E_hse_eV.isna() & df.E_hse_last_eV.notna() & df.E_pbe_eV.notna()
    df.loc[prov, "E_hse_eV"] = df.loc[prov, "E_hse_last_eV"]
    provisional = ", ".join(df.loc[prov, "run"])

    # per structure: the lowest-HSE run (its PBE energy from the same run); S0 energy for the S0 column
    best = {}
    for name, g in df.groupby("system", sort=False):
        g = g.dropna(subset=["E_hse_eV"])
        best[name] = g.loc[g.E_hse_eV.idxmin()] if len(g) else None
    names = [s[0] for s in structures()]
    pairs = [(names[0], names[1]), (names[2], names[3])]             # (Co site, empty site) x 2, structures() order
    if any(best[n] is None for p in pairs for n in p):
        print("ddE_f: waiting for %s" % ", ".join(n for p in pairs for n in p if best[n] is None))
        return
    ef = {col: [best[c][col] - best[e][col] for c, e in pairs] for col in ("E_S0_eV", "E_pbe_eV", "E_hse_eV")}
    dd = {col: v[0] - v[1] for col, v in ef.items()}
    delta = dd["E_hse_eV"] - dd["E_pbe_eV"]
    res = pd.DataFrame([{"quantity": "E_f(%s)" % pairs[k][0], "S0_PBE_D3_eV": ef["E_S0_eV"][k],
                         "PBE_D3_SG15_Gamma_eV": ef["E_pbe_eV"][k], "HSE06_D3_SG15_Gamma_eV": ef["E_hse_eV"][k]}
                        for k in (0, 1)] +
                       [{"quantity": "ddE_f (Co-N3C - Co-N2OC)", "S0_PBE_D3_eV": dd["E_S0_eV"],
                         "PBE_D3_SG15_Gamma_eV": dd["E_pbe_eV"], "HSE06_D3_SG15_Gamma_eV": dd["E_hse_eV"],
                         "delta_HSE_eV": delta, "HSE_estimate_eV": dd["E_S0_eV"] + delta}])
    res["provisional_runs"] = provisional
    res.to_csv(os.path.join(DATA, "stability_hse_ddef.csv"), index=False, float_format="%.4f")
    print(res.to_string(index=False))
    print("runs used: " + ", ".join(best[n]["run"] for p in pairs for n in p))
    if provisional:
        print("PROVISIONAL (EXX not converged, last outer step): " + provisional)


if __name__ == "__main__":
    {"inputs": inputs, "long": inputs_long, "analyse": analyse}[sys.argv[1] if len(sys.argv) > 1 else "inputs"]()
