"""Spin density (pp.x) and projected DOS (projwfc.x) for the two pyrolysis-stability Co sites, for the viewer.

    python dft/pdos_inputs.py        # writes runs/graphene/<site>/pdos_k4_<state>/ for bare and H_M
    python dft/pdos_inputs.py all    # descriptor test (12-11): runs/graphene/<motif>/pdos_scf_bare/ for every site_ok
                                     # motif of data/dgh_graphene.csv (its bare_ref SCF), projwfc.x on the 3x3x1 SCF only

`all`: SCF + projwfc.x, no pp.x and no nscf (the SCF and 4x4x1 nscf PDOS of the two Co sites agreed within 0.02 eV in
eps_d, data/pdos_dband.txt). Resources 16 cores, 20 GB (the 3x3x1 SCF alone, seff ~13.5 GB), 3 h (SCF 35-45 min).
The two Co sites are skipped: their pdos_k4_bare/pdos_scf.tgz is the same calculation.

One Curta array task per directory (submit.sh defaults: 16 cores, 20 GB, 6 h):
  relax.in   = the state's 3x3x1 scf.in (relaxed geometry, lowest spin state; data/dft_spin.csv), run as a single
               point (`gamma_only` marker: submit.sh skips its own SCF step, step.py pwdone checks the single point)
  post.sh    = pp.x spin density rho_up - rho_down (cube, gzipped); projwfc.x on the 3x3x1 SCF (pdos_scf.tgz, a
               fallback); nscf 4x4x1 with 200 bands and projwfc.x PDOS (pdos.tgz), while pw.x's files are in /dev/shm.
  resources  = MEM=44G: the first array 27001597 (nscf 6x6x1, 20 k x 2 spins x 200 bands, ~0.77 GB of wavefunctions
               per k and spin, ~30 GB in /dev/shm, which counts against the job memory) ran out of 20 GB in nscf.
               4x4x1 halves that (~15 GB, held in memory and written to the save at the end) + ~9 GB for pw.x.
               Curta main nodes have no node-local disk (sinfo TMP_DISK 0), so /dev/shm stays.
pp.x, projwfc.x and pw.x take outdir from ESPRESSO_TMPDIR (set by submit.sh), so the inputs carry no outdir.
Directory names avoid the bare*/H_* globs of dft/analyse.py; site/viewer/export.py skips pdos_*.
"""
import json
import os
import re

RUNS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "graphene")
SITES = ["Co-N3C_DV", "Co-N2OC_DV_NONC"]
STATES = ["bare", "H_M"]
NBND = 200          # SCF used 180/181 states for 300/302 electrons; 200 reaches further above E_F for the PDOS
KPTS_NSCF = "4 4 1 0 0 0"
TAG = "pdos_k4_"     # pdos_<state> (6x6x1) were the first try, 27001597; their spin.cube.gz are fine
RESOURCES = "NTASKS=16\nMEM=44G\nHOURS=6\n"

PP_IN = """&INPUTPP
  prefix = 'pw'
  filplot = 'spin.dat'
  plot_num = 6
/
&PLOT
  iflag = 3
  output_format = 6
  fileout = 'spin.cube'
/
"""
PROJWFC_IN = """&PROJWFC
  prefix = 'pw'
  ngauss = 0
  degauss = 0.005
  DeltaE = 0.02
  filpdos = 'pdos'
/
"""
POST_SH = r"""# spin density (pp.x), nscf 6x6x1 and PDOS (projwfc.x) from the SCF in relax.in (dft/pdos_inputs.py)
nk=1; grep -q "nspin = 2" relax.in && nk=2
left() {    # seconds left in this job (squeue %L: [D-]HH:MM:SS, MM:SS)
    squeue -h -j $SLURM_JOB_ID -o %L | awk -F'[-:]' '{n=NF; s=$n+60*$(n-1); if(n>2) s+=3600*$(n-2); if(n>3) s+=86400*$(n-3); print s}'
}
if ! grep -q "JOB DONE" pp.out 2>/dev/null; then
    mpirun pp.x -in pp.in > pp.out
    rm -f spin.dat && gzip -f spin.cube
fi
if [ ! -f pdos_scf.tgz ]; then      # PDOS of the 3x3x1 SCF first (180 bands): kept if the nscf fails
    sed "s/filpdos = 'pdos'/filpdos = 'scfpdos'/" projwfc.in > projwfc_scf.in
    mpirun projwfc.x -nk $nk -in projwfc_scf.in > projwfc_scf.out
    grep -q "JOB DONE" projwfc_scf.out && tar czf pdos_scf.tgz scfpdos.pdos_* && rm -f scfpdos.pdos_* && gzip -f projwfc_scf.out
fi
s=$(( $(left) - 1800 )); [ $s -gt 600 ] && sed -i "s/max_seconds = [0-9]*/max_seconds = $s/" nscf.in
mpirun pw.x -nk $nk -in nscf.in > nscf.out
grep -q "JOB DONE" nscf.out || exit 1
mpirun projwfc.x -nk $nk -in projwfc.in > projwfc.out
grep -q "JOB DONE" projwfc.out || exit 1
tar czf pdos.tgz pdos.pdos_* && rm -f pdos.pdos_*
gzip -f projwfc.out
grep -q "JOB DONE" pp.out && [ -f spin.cube.gz ] && [ -f pdos.tgz ] && [ -f pdos_scf.tgz ]
"""


def nscf(scf):
    """nscf input from the 3x3x1 scf.in: same density and settings, 6x6x1 k, NBND bands."""
    t = scf.replace("calculation = 'scf'", "calculation = 'nscf'")
    t = re.sub(r"K_POINTS automatic\n\s*3 3 1 0 0 0", "K_POINTS automatic\n  " + KPTS_NSCF, t)
    t = re.sub(r"(?m)^(\s*)nspin = 2\n", r"\g<1>nspin = 2\n\g<1>nbnd = %d\n" % NBND, t)
    assert "'nscf'" in t and KPTS_NSCF in t and "nbnd" in t, "nscf input not made"
    return t


RES_ALL = "NTASKS=16\nMEM=20G\nHOURS=3\n"
POST_ALL = r"""# projwfc.x PDOS on the 3x3x1 SCF in relax.in (dft/pdos_inputs.py all)
nk=1; grep -q "nspin = 2" relax.in && nk=2
mpirun projwfc.x -nk $nk -in projwfc.in > projwfc.out
grep -q "JOB DONE" projwfc.out || exit 1
tar czf pdos_scf.tgz pdos.pdos_* && rm -f pdos.pdos_*
gzip -f projwfc.out
[ -f pdos_scf.tgz ]
"""


def motif_dir(m):
    return m.replace(":", "_").replace("=", "")


def all_sites():
    """pdos_scf_bare/ for every site_ok motif: relax.in = its bare_ref 3x3x1 SCF (scf.in, or relax.in of a single point)."""
    import pandas as pd
    d = pd.read_csv(os.path.join(os.path.dirname(RUNS), "..", "..", "data", "dgh_graphene.csv"))
    s = d[d.site_ok == True].drop_duplicates("motif")            # noqa: E712
    n = 0
    for m, b in zip(s.motif, s.bare_ref):
        md = os.path.join(RUNS, motif_dir(m))
        if os.path.exists(os.path.join(md, TAG + "bare", "pdos_scf.tgz")):
            continue                                              # the two Co sites
        src = os.path.join(md, b)
        name = "scf" if os.path.exists(os.path.join(src, "scf.in")) else "relax"
        scf = open(os.path.join(src, name + ".in")).read()
        out = open(os.path.join(src, name + ".out")).read()
        assert "calculation = 'scf'" in scf and "3 3 1 0 0 0" in scf, src + ": not a 3x3x1 SCF"
        assert "JOB DONE" in out and "convergence has been achieved" in out, src + ": SCF not finished"
        dd = os.path.join(md, "pdos_scf_bare")
        if os.path.exists(dd):
            print("%s exists, left as it is" % dd)
            continue
        os.makedirs(dd)
        scf = re.sub(r"max_seconds = \d+", "max_seconds = 9000", scf)    # 2.5 h of the 3 h: projwfc.x needs the rest
        files = {"relax.in": scf, "projwfc.in": PROJWFC_IN, "post.sh": POST_ALL, "gamma_only": "", "resources": RES_ALL}
        for fn, text in files.items():
            with open(os.path.join(dd, fn), "w") as f:
                f.write(text)
        meta = json.load(open(os.path.join(src, "meta.json")))
        meta.update(state="pdos_scf_bare", start="%s/%s.in (3x3x1 SCF, bare_ref)" % (b, name),
                    note="projwfc.x PDOS on the 3x3x1 SCF (d-band descriptor test)")
        json.dump(meta, open(os.path.join(dd, "meta.json"), "w"), indent=1)
        n += 1
    print("wrote %d pdos_scf_bare dirs" % n)


def main():
    for site in SITES:
        for state in STATES:
            src = os.path.join(RUNS, site, state)
            scf = open(os.path.join(src, "scf.in")).read()
            out = open(os.path.join(src, "scf.out")).read()
            assert "calculation = 'scf'" in scf and "3 3 1 0 0 0" in scf
            assert "JOB DONE" in out and "convergence has been achieved" in out, src + ": SCF not finished"
            d = os.path.join(RUNS, site, TAG + state)
            if os.path.exists(d):
                print("%s exists, left as it is" % d)
                continue
            os.makedirs(d)
            files = {"relax.in": scf, "nscf.in": nscf(scf), "pp.in": PP_IN, "projwfc.in": PROJWFC_IN,
                     "post.sh": POST_SH, "gamma_only": "", "resources": RESOURCES}
            for name, text in files.items():
                with open(os.path.join(d, name), "w") as f:
                    f.write(text)
            meta = json.load(open(os.path.join(src, "meta.json")))
            meta.update(state=TAG + state, start="%s/scf.in (3x3x1 SCF at the relaxed geometry)" % state,
                        note="pp.x spin density + nscf %s, nbnd %d + projwfc.x PDOS" % (KPTS_NSCF[:5], NBND))
            json.dump(meta, open(os.path.join(d, "meta.json"), "w"), indent=1)
            print("wrote", os.path.relpath(d, os.path.dirname(RUNS)))


if __name__ == "__main__":
    import sys
    all_sites() if sys.argv[1:] == ["all"] else main()
