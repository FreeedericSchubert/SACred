"""R0 of paper/stability_plan.md: the method ladder on small systems with experimental values (data/benchmark_exp.csv)
before it is used on the sites. Rungs: pbe_d3, pbe (no D3), u<U>_d3 (PBE+U, ortho-atomic projectors on Co 3d,
U = 1..5 eV), hse_d3 (HSE06 single points at the geometry of the chosen rung, stage 2).

    python dft/bench.py inputs           # stage 1 -> dft/runs/bench/<system>/<rung>, list in dft/bench_r0.txt
    python dft/bench.py phonons <rung>   # stage 1b inputs from the finished stage-1 runs of that rung
    python dft/bench.py stage1           # stage 1 analysis (0 K, all rungs) -> data/bench_stage1.csv
    python dft/bench.py thermo <rung>    # stage 1b analysis -> data/bench_thermo_<rung>.csv
    python dft/bench.py checks           # checks of the stage-1 first pass -> dft/runs/bench/check, dft/bench_checks.txt
    python dft/bench.py checks_report    # their analysis -> data/bench_checks.csv
    python dft/bench.py stage2_inputs    # stage 2 (HSE06-D3//PBE-D3) -> dft/runs/bench/<system>/hse_d3, dft/bench_r0_stage2.txt
    python dft/bench.py stage2           # stage 2 analysis -> data/bench_stage2.csv
    python dft/bench.py nc_inputs        # SG15 cutoff test and HSE probe -> nc_ecut, hse_d3_nc_probe, dft/bench_r0_nc.txt
    python dft/bench.py nc_report        # their analysis -> data/bench_nc.csv
    python dft/bench.py diag_inputs      # HSE probe diagnosis (q = k, k6, degauss, fixed moment) -> dft/bench_r0_diag.txt

Stage 1b (harmonic ab initio thermodynamics, compared with NIST-JANAF G(T), S(T), H(T)):
- N2, H2, NH3, H2O (<mol>/vib_<rung>): central finite differences (+-0.01 A, every atom and axis) in one job:
  relax.in is the SCF at the relaxed geometry, post.sh loops over disp_*.in (restart from its density).
  Ideal gas + rigid rotor + harmonic oscillator (ASE IdealGasThermo, 1 bar).
- Co_hcp, Co_fcc, CoO (<system>/phon_<rung>/disp-NNN): phonopy supercells (hcp 4x4x2, fcc 4x4x4 of the
  primitive cell, CoO 2x2x2 of the AFM-II cell, 32-64 atoms), one SCF job per displacement, k mesh scaled down.
  Harmonic F_vib(T); no thermal expansion, no electronic or magnetic entropy (JANAF's Co includes both).
- Compared: N2 + 3 H2 -> 2 NH3 and Co + H2O -> CoO + H2 (Delta_r G at 0-1500 K); S, Cp, H-H298 of Co; the
  hcp -> fcc temperature (JANAF 700 K); frequencies and ZPE of the molecules (data/benchmark_exp.csv).
- Inputs are the stage-1 inputs of the same rung (same D3, U, spin, species) at the stage-1 geometry, so the
  thermodynamics and the 0 K energies use one Hamiltonian. CoO only at +U rungs makes sense (PBE CoO is
  near-metallic); U does not act on the molecules, so thermo at a +U rung takes them from pbe_d3.

Systems and what they test:
- Co_hcp, Co_fcc (vc-relax): the metal reference (lattice, moment, hcp-fcc energy); PBE-D3 is S0's bulk/Co_tight and
  bulk/Co_fcc_tight, so only the other rungs are here.
- Co_atom (scf, isolated, 3 muB): cohesive energy at each rung.
- CoO (AFM-II, 4 atoms, vc-relax): metal -> localised Co(II), via Co + H2O -> CoO + H2 against the experimental
  formation enthalpies (O2 drops out). CoO/hp: the linear-response U of Co (hp.x) at the PBE ground state.
- N2, H2, NH3, H2O (relax, isolated): gas references; N2 + 3 H2 -> 2 NH3. U does not act on them (no Co).
- N2/hse_d3_test: HSE06-D3 at the starting geometry, with the slab dipole correction, to see on Curta whether QE 7.1 takes D3 with HSE and EXX with
  the GBRV ultrasoft potentials, before any HSE run on the sites.

Settings as dft/qe.py and the tight thresholds of S0 (make_inputs.TIGHT). Molecules and the atom: 15 A box, Gamma,
Martyna-Tuckerman isolated boundary conditions instead of the slab dipole correction.
"""
import io
import json
import os
import re
import sys

import numpy as np
from ase import Atoms
from ase.build import bulk, molecule
from ase.io import read

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qe import pw_input
from make_inputs import KPTS_BULK, ROOT, tighten

BENCH = os.path.join(ROOT, "bench")
U_VALUES = (1, 2, 3, 4, 5)                   # eV, on Co 3d
BOX = 15.0                                   # A, molecules and the Co atom
A_COO = 4.26                                 # A, rock-salt start (relaxed)
KPTS_COO = (8, 8, 8)                         # AFM-II rhombohedral cell, |a_i| = 5.2 A
RES_SMALL = "NTASKS=4\nMEM=4G\nHOURS=2\n"
RES_COO = "NTASKS=8\nMEM=8G\nHOURS=4\n"         # 4 atoms, 8x8x8 k, AFM: slower SCF than the metal
# Co atom +U: Gamma through the k-point code (complex wavefunctions) needs about twice the memory of the Gamma-only
# PBE atom: pw.x estimates 5.16 GB (2.79 GB for pbe); the first runs died OUT_OF_MEMORY at 4 GB
RES_ATOM_U = "NTASKS=4\nMEM=8G\nHOURS=4\n"
SLAB_LINES = ("tefield", "dipfield", "edir", "emaxpos", "eopreg", "eamp")


def no_d3(text):
    return re.sub(r"(?m)^\s*(vdw_corr|dftd3_version) = .*\n", "", text)


def with_u(text, u, labels=("Co",)):
    """PBE+U: HUBBARD card (QE >= 7.1), ortho-atomic projectors, the same U on every Co species."""
    return text.rstrip("\n") + "\n\nHUBBARD (ortho-atomic)\n" + "".join(
        "  U %s-3d %s\n" % (lab, u) for lab in labels)


def with_hse(text, nq=(1, 1, 1)):
    """HSE06 (QE input_dft 'hse'); Fock q mesh nq. ecutfock stays at its default (ecutrho)."""
    extra = "  input_dft = 'hse'\n  nqx1 = %d\n  nqx2 = %d\n  nqx3 = %d\n" % nq
    return re.sub(r"(?m)^(\s*ecutrho = .*\n)", lambda m: m.group(1) + extra, text, count=1)


def isolated(text, tot_mag=None):
    """Molecule or atom in a box: drop the slab dipole correction, Martyna-Tuckerman instead; nosym stays."""
    text = re.sub(r"(?m)^\s*(%s) = .*\n" % "|".join(SLAB_LINES), "", text)
    extra = "  assume_isolated = 'mt'\n"
    if tot_mag is not None:
        extra += "  tot_magnetization = %d\n" % tot_mag
    return re.sub(r"(?m)^(\s*ecutrho = .*\n)", lambda m: m.group(1) + extra, text, count=1)


def afm_species(text):
    """CoO: the second Co becomes species Co2 with the opposite starting moment (AFM-II)."""
    text = text.replace("  ntyp = 2\n", "  ntyp = 3\n")
    m = re.search(r"(?m)^  starting_magnetization\(1\) = (\S+)\n", text)
    text = text.replace(m.group(0), m.group(0) + "  starting_magnetization(3) = -%s\n" % m.group(1))
    sp = re.search(r"(?m)^  Co (.*)\n", text)
    text = text.replace(sp.group(0), "  Co1" + sp.group(1)[1:] + "\n", 1)
    i = text.index("ATOMIC_SPECIES")
    j = text.index("\n\n", i)
    text = text[:j] + "\n  Co2" + sp.group(1)[1:] + text[j:]
    head, pos = text.split("ATOMIC_POSITIONS angstrom\n")
    pos = re.sub(r"(?m)^  Co  ", "  Co1 ", pos, count=1)
    pos = re.sub(r"(?m)^  Co  ", "  Co2 ", pos, count=1)
    return head + "ATOMIC_POSITIONS angstrom\n" + pos


def coo():
    """Rock salt CoO in the AFM-II cell: ferromagnetic (111) planes, alternating; Co at 0 and (a, a, a)."""
    a = A_COO
    cell = a * np.array([[1, .5, .5], [.5, 1, .5], [.5, .5, 1]])
    return Atoms("CoCoOO", positions=a * np.array([[0, 0, 0], [1, 1, 1], [.5, .5, .5], [1.5, 1.5, 1.5]]),
                 cell=cell, pbc=True)


def in_box(atoms):
    atoms = atoms.copy()
    atoms.set_cell([BOX, BOX, BOX])
    atoms.center()
    atoms.pbc = True
    return atoms


def write(path, text, meta, resources=RES_SMALL, post=None, files=None):
    """relax.in (any calculation type), meta.json, gamma_only (no separate SCF), resources; post: shell lines run
    after pw.x in the same job (post.sh, e.g. hp.x on pw.x's files in /dev/shm; submit.sh, step.py done needs
    post.done); files: {name: text} extra inputs. Never overwrites."""
    if os.path.exists(os.path.join(path, "relax.in")):
        return False
    os.makedirs(path, exist_ok=True)
    open(os.path.join(path, "relax.in"), "w").write(text)
    json.dump(meta, open(os.path.join(path, "meta.json"), "w"), indent=1)
    open(os.path.join(path, "gamma_only"), "w").close()
    open(os.path.join(path, "resources"), "w").write(resources)
    if post:
        open(os.path.join(path, "post.sh"), "w").write(post)
    for name, body in (files or {}).items():
        open(os.path.join(path, name), "w").write(body)
    return True


def inputs():
    runs = []

    def add(system, rung, text, start, **kw):
        path = os.path.join(BENCH, system, rung)
        write(path, text, {"system": system, "rung": rung, "start": start, "stage": "R0 stage 1"}, **kw)
        runs.append(path)

    # metal: hcp from the vc-relaxed PBE-D3 cell of bulk/Co, fcc from a = 3.52 A
    hcp = read(os.path.join(ROOT, "bulk", "Co", "relax.out"), format="espresso-out", index=-1)
    hcp.set_constraint()
    for name, atoms, struct in (("Co_hcp", hcp, "hcp"), ("Co_fcc", bulk("Co", "fcc", a=3.52), "fcc")):
        base = tighten(pw_input(atoms, "vc-relax", kpts=KPTS_BULK[struct]), "vc-relax")
        add(name, "pbe", no_d3(base), "PBE-D3 cell of bulk/Co" if struct == "hcp" else "a = 3.52 A")
        for u in U_VALUES:
            add(name, "u%d_d3" % u, with_u(base, u), "as pbe")
    # Co atom, 3 muB (3d7 4s2, 4F), smeared (spherical) occupations: Gaussian, since MV can push occupations
    # outside [0, 1] in a degenerate shell. D3 of one atom is zero (images 15 A apart: < 1e-5 eV), so the
    # pbe atom also serves pbe_d3, and the u rungs keep the D3 lines only to match the bulk inputs.
    atom = tighten(isolated(pw_input(in_box(Atoms("Co")), "scf", moments={"Co": 3}), tot_mag=3), "scf")
    atom = atom.replace("K_POINTS automatic\n  3 3 1 0 0 0", "K_POINTS gamma").replace("'mv'", "'gaussian'")
    add("Co_atom", "pbe", no_d3(atom), "isolated atom, tot_magnetization 3")
    # +U rungs: ortho-atomic projectors are not implemented for K_POINTS gamma in QE 7.1 (orthoUwfc aborts), so
    # Gamma through the general k-point code
    atom_k = atom.replace("K_POINTS gamma", "K_POINTS automatic\n  1 1 1 0 0 0")
    for u in U_VALUES:
        add("Co_atom", "u%d_d3" % u, with_u(atom_k, u), "as pbe, Gamma as a 1x1x1 mesh", resources=RES_ATOM_U)
    # CoO, AFM-II, 3 muB starting moments
    base = afm_species(tighten(pw_input(coo(), "vc-relax", kpts=KPTS_COO, moments={"Co": 3}), "vc-relax"))
    lab = ("Co1", "Co2")
    add("CoO", "pbe_d3", base, "rock salt a = %.2f A, AFM-II" % A_COO, resources=RES_COO)
    add("CoO", "pbe", no_d3(base), "as pbe_d3", resources=RES_COO)
    for u in U_VALUES:
        add("CoO", "u%d_d3" % u, with_u(base, u, lab), "as pbe_d3", resources=RES_COO)
    # linear-response U at the PBE ground state: SCF with U ~ 0 (switches the projectors on), then hp.x
    # (hp.x reads pw.x's files from ESPRESSO_TMPDIR, so it runs in the same job: post.sh). Without D3: hp.x 7.1
    # segfaults after the D3 setup, and D3 (no density dependence) does not enter the response anyway.
    scf = re.sub(r"calculation = '\S+'", "calculation = 'scf'", with_u(no_d3(base), "1.0e-8", lab))
    hp = ("&INPUTHP\n  prefix = 'pw'\n  nq1 = 2\n  nq2 = 2\n  nq3 = 2\n  conv_thr_chi = 1.0d-6\n"
          "  iverbosity = 2\n/\n")
    add("CoO", "hp", scf, "rock salt a = %.2f A (experimental, not relaxed), AFM-II, U = 1e-8 eV" % A_COO,
        resources="NTASKS=8\nMEM=8G\nHOURS=4\n", post="mpirun hp.x -in hp.in > hp.out\n", files={"hp.in": hp})
    # molecules, closed shell (no metal: not spin-polarised)
    for name in ("N2", "H2", "NH3", "H2O"):
        base = tighten(isolated(pw_input(in_box(molecule(name)), "relax")), "relax")
        add(name, "pbe_d3", base, "ASE g2 geometry (experimental)")
        add(name, "pbe", no_d3(base), "ASE g2 geometry (experimental)")
    # HSE test with the slab settings of the site runs (dipole correction, nosym), not Martyna-Tuckerman:
    # it checks HSE + D3 + EXX with GBRV USPP + tefield in QE 7.1 (N2 is neutral and has no dipole)
    n2 = tighten(pw_input(in_box(molecule("N2")), "scf"), "scf")
    n2 = with_hse(n2.replace("K_POINTS automatic\n  3 3 1 0 0 0", "K_POINTS gamma"))
    add("N2", "hse_d3_test", n2, "ASE g2 geometry (experimental), single point, slab settings")
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "bench_r0.txt"), "w").write("\n".join(rel) + "\n")
    print("R0 stage 1: %d run directories (dft/bench_r0.txt)" % len(rel))




# ---------------------------------------------------------------- stage 1b: harmonic thermodynamics
DATA = os.path.join(os.path.dirname(os.path.dirname(ROOT)), "data")
DELTA = 0.01                                     # A, finite-difference step and phonopy displacement
GAS = {"N2": ("linear", 2), "H2": ("linear", 2), "NH3": ("nonlinear", 3), "H2O": ("nonlinear", 2)}
SOLID = {"Co_hcp": (4, 4, 2), "Co_fcc": (4, 4, 4), "CoO": (2, 2, 2)}     # supercell of the stage-1 cell
FU = {"Co_hcp": 2, "Co_fcc": 1, "CoO": 2}        # formula units (Co, Co, CoO) per stage-1 cell
RES_VIB = "NTASKS=4\nMEM=4G\nHOURS=4\n"
# 64-atom Co cells (user, 2026-12-03: keep 64 atoms, 24 h): ~650 bands, 42 (hcp) / 18 (fcc) irreducible k, wavefunctions
# ~17 / 7 GB in memory plus ~10 GB overhead (S0 graphene: 3 GB wfc, seff 13.5 GB); check with seff
RES_PHON = {"Co_hcp": "NTASKS=24\nMEM=40G\nHOURS=24\n", "Co_fcc": "NTASKS=24\nMEM=32G\nHOURS=24\n",
            "CoO": "NTASKS=16\nMEM=20G\nHOURS=6\n"}
T_GRID = np.array([298.15] + list(range(400, 1600, 100)), float)
EV = 96.48533                                    # kJ/mol per eV
JANAF = {"NH3": "H-083", "H2O": "H-064", "CoO": "Co-013", "Co": "Co-002"}
POST_VIB = """# finite differences: every disp_*.in once, restarted from the previous density (same prefix, /dev/shm)
for f in disp_*.in; do
    o=${f%.in}.out
    grep -q "convergence has been achieved" "$o" 2>/dev/null && grep -q "JOB DONE" "$o" && continue
    mpirun pw.x -in "$f" > "$o"
done
for f in disp_*.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def stage1_dir(system, rung):
    """Stage-1 run of a system at a rung; the PBE-D3 metal is S0's bulk run."""
    if rung == "pbe_d3" and system in ("Co_hcp", "Co_fcc"):
        return os.path.join(ROOT, "bulk", {"Co_hcp": "Co_tight", "Co_fcc": "Co_fcc_tight"}[system])
    return os.path.join(BENCH, system, rung)


def finished(path, out="relax.out"):
    f = os.path.join(path, out)
    if not os.path.exists(f):
        return False
    t = open(f).read()
    return "JOB DONE" in t and ("End final coordinates" in t or "calculation = 'scf'" in
                                open(os.path.join(path, "relax.in")).read())


def final(path, out="relax.out"):
    """Last structure and energy (eV) of a pw.x output; forces (eV/A) if printed. The HUBBARD OCCUPATIONS blocks of
    QE 7.1 (+U runs) are cut first: ASE's parser only skips the old write_ns format and else aborts after the SCF."""
    text = re.sub(r" *=+ HUBBARD OCCUPATIONS =+\n.*?Number of occupied Hubbard levels.*?\n\n", "",
                  open(os.path.join(path, out)).read(), flags=re.S)
    return read(io.StringIO(text), format="espresso-out", index=-1)


def block(text, header, n):
    """The n lines after a card header."""
    lines = text.split("\n")
    i = lines.index(header)
    return lines[i + 1:i + 1 + n]


def labels_of(text):
    nat = int(re.search(r"nat = (\d+)", text).group(1))
    return [l.split()[0] for l in block(text, "ATOMIC_POSITIONS angstrom", nat)]


def moments_of(text, labels):
    """Sign of the starting moment per atom (phonopy symmetry must keep Co1 and Co2 of AFM CoO apart)."""
    species = [l.split()[0] for l in block(text, "ATOMIC_SPECIES", 16) if l.strip()]
    mag = {species[int(i) - 1]: float(m) for i, m in re.findall(r"starting_magnetization\((\d+)\) = (\S+)", text)}
    return [float(np.sign(mag.get(l, 0.0))) for l in labels]


def place(text, atoms, labels):
    """Same input, new cell and positions (any calculation type)."""
    nat = int(re.search(r"nat = (\d+)", text).group(1))
    text = re.sub(r"nat = \d+", "nat = %d" % len(atoms), text)
    lines = text.split("\n")
    i = lines.index("CELL_PARAMETERS angstrom")
    lines[i + 1:i + 4] = ["  %14.8f %14.8f %14.8f" % tuple(v) for v in atoms.cell]
    i = lines.index("ATOMIC_POSITIONS angstrom")
    lines[i + 1:i + 1 + nat] = ["  %-3s %14.8f %14.8f %14.8f" % (l, *p) for l, p in zip(labels, atoms.positions)]
    return "\n".join(lines)


def with_structure(text, atoms, labels, kpts=None, restart=False):
    """A stage-1 input as an SCF of another structure: same settings, new cell, positions and k mesh."""
    text = re.sub(r"calculation = '\S+'", "calculation = 'scf'", text)
    text = place(re.sub(r"(?ms)^&CELL\n.*?^/\n", "", text), atoms, labels)
    if kpts:
        text = re.sub(r"K_POINTS automatic\n.*\n", "K_POINTS automatic\n  %d %d %d 0 0 0\n" % tuple(kpts), text)
    if restart:
        text = text.replace("&ELECTRONS\n", "&ELECTRONS\n  startingwfc = 'file'\n  startingpot = 'file'\n")
    return text


def vib_inputs(mol, rung):
    src = stage1_dir(mol, rung)
    template = open(os.path.join(src, "relax.in")).read()
    atoms, labels = final(src), labels_of(template)
    files = {}
    for i in range(len(atoms)):
        for a, ax in enumerate("xyz"):
            for sign, tag in ((1, "p"), (-1, "m")):
                d = atoms.copy()
                d.positions[i, a] += sign * DELTA
                files["disp_%02d%s%s.in" % (i, ax, tag)] = with_structure(template, d, labels, restart=True)
    path = os.path.join(BENCH, mol, "vib_" + rung)
    write(path, with_structure(template, atoms, labels),
          {"system": mol, "rung": rung, "stage": "R0 stage 1b", "start": "relaxed geometry of " +
           os.path.relpath(src, ROOT), "delta_A": DELTA}, resources=RES_VIB, post=POST_VIB, files=files)
    return [path]


def phonopy_cell(system, rung):
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    src = stage1_dir(system, rung)
    template = open(os.path.join(src, "relax.in")).read()
    atoms, labels = final(src), labels_of(template)
    unit = PhonopyAtoms(symbols=atoms.get_chemical_symbols(), cell=atoms.cell[:],
                        scaled_positions=atoms.get_scaled_positions(), magnetic_moments=moments_of(template, labels))
    ph = Phonopy(unit, supercell_matrix=np.diag(SOLID[system]), primitive_matrix=None)
    sc = ph.supercell
    sc_labels = [labels[ph.supercell.u2u_map[j]] for j in ph.supercell.s2u_map]
    return ph, template, sc_labels


def phonon_inputs(system, rung):
    from ase import Atoms as A
    ph, template, sc_labels = phonopy_cell(system, rung)
    ph.generate_displacements(distance=DELTA)
    base = os.path.join(BENCH, system, "phon_" + rung)
    os.makedirs(base, exist_ok=True)
    if not os.path.exists(os.path.join(base, "phonopy_disp.yaml")):
        ph.save(os.path.join(base, "phonopy_disp.yaml"))
    k = re.search(r"K_POINTS automatic\n\s*(\d+) (\d+) (\d+)", template).groups()
    kpts = [max(1, -(-int(n) // m)) for n, m in zip(k, SOLID[system])]
    paths = []
    for n, sc in enumerate(ph.supercells_with_displacements, 1):
        atoms = A(sc.symbols, cell=sc.cell, scaled_positions=sc.scaled_positions, pbc=True)
        path = os.path.join(base, "disp-%03d" % n)
        write(path, with_structure(template, atoms, sc_labels, kpts=kpts),
              {"system": system, "rung": rung, "stage": "R0 stage 1b", "supercell": SOLID[system],
               "displacement": n, "kpts": kpts}, resources=RES_PHON[system])
        paths.append(path)
    return paths


def phonons(rung):
    """Stage 1b inputs for every system whose stage-1 run at this rung has finished."""
    runs, missing = [], []
    for system in list(GAS) + list(SOLID):
        src = stage1_dir(system, rung)
        if not os.path.exists(os.path.join(src, "relax.in")):
            continue
        if not finished(src):
            missing.append(system)
            continue
        runs += (vib_inputs if system in GAS else phonon_inputs)(system, rung)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    out = os.path.join(os.path.dirname(ROOT), "bench_r0b_%s.txt" % rung)
    open(out, "w").write("\n".join(rel) + "\n")
    print("R0 stage 1b, %s: %d run directories (%s)" % (rung, len(rel), os.path.relpath(out, os.path.dirname(ROOT))))
    if missing:
        print("stage 1 not finished (no inputs yet):", ", ".join(missing))


# ---- analysis
def hessian_modes(atoms, forces):
    """Harmonic energies (eV) from central differences; forces[(i, axis, sign)] = (N, 3) array.
    The 5 (linear) or 6 lowest modes (translation, rotation) are dropped by the caller."""
    from ase import units
    n = len(atoms)
    H = np.zeros((3 * n, 3 * n))
    for i in range(n):
        for a in range(3):
            H[3 * i + a] = -(forces[(i, a, 1)] - forces[(i, a, -1)]).ravel() / (2 * DELTA)
    H = (H + H.T) / 2
    m = np.repeat(atoms.get_masses(), 3)
    w2 = np.linalg.eigvalsh(H / np.sqrt(np.outer(m, m)))
    s = units._hbar * 1e10 / np.sqrt(units._e * units._amu)
    return np.sort(s * np.sign(w2) * np.sqrt(np.abs(w2)))


def gas(mol, rung):
    """IdealGasThermo of a molecule from its vib_<rung> run, and the harmonic energies (eV)."""
    from ase.thermochemistry import IdealGasThermo
    path = os.path.join(BENCH, mol, "vib_" + rung)
    eq = final(path)
    forces = {}
    for i in range(len(eq)):
        for a, ax in enumerate("xyz"):
            for sign, tag in ((1, "p"), (-1, "m")):
                forces[(i, a, sign)] = final(path, "disp_%02d%s%s.out" % (i, ax, tag)).get_forces()
    geometry, sigma = GAS[mol]
    mol_atoms = eq.copy()
    mol_atoms.pbc = False
    nvib = 3 * len(eq) - (5 if geometry == "linear" else 6)
    e = hessian_modes(eq, forces)[-nvib:]
    return IdealGasThermo(vib_energies=e, geometry=geometry, potentialenergy=eq.get_potential_energy(),
                          atoms=mol_atoms, symmetrynumber=sigma, spin=0, ignore_imag_modes=True), e


def solid(system, rung, temps):
    """E0 (eV per formula unit) and harmonic F_vib, S (eV, eV/K per formula unit) and Cv (J/(K mol)) from phonopy."""
    import phonopy
    base = os.path.join(BENCH, system, "phon_" + rung)
    ph = phonopy.load(os.path.join(base, "phonopy_disp.yaml"), primitive_matrix="P", produce_fc=False, log_level=0)
    n = len(ph.supercells_with_displacements)
    ph.forces = np.array([final(os.path.join(base, "disp-%03d" % k)).get_forces() for k in range(1, n + 1)])
    ph.produce_force_constants()
    ph.run_mesh(60.0)
    ph.run_thermal_properties(temperatures=temps)
    tp = ph.get_thermal_properties_dict()
    fu = FU[system]
    e0 = final(stage1_dir(system, rung)).get_potential_energy() / fu
    return e0, tp["free_energy"] / EV / fu, tp["entropy"] / EV / 1000 / fu, tp["heat_capacity"] / fu


def janaf(species):
    """NIST-JANAF table (cached in data/janaf/): {T: (Cp, S, -(G-H298)/T, H-H298, dfH, dfG)}, transition rows dropped."""
    path = os.path.join(DATA, "janaf", JANAF[species] + ".txt")
    if not os.path.exists(path):
        import urllib.request
        os.makedirs(os.path.dirname(path), exist_ok=True)
        req = urllib.request.Request("https://janaf.nist.gov/tables/%s.txt" % JANAF[species],
                                     headers={"User-Agent": "Mozilla/5.0"})
        open(path, "wb").write(urllib.request.urlopen(req, timeout=60).read())
    rows = {}
    for line in open(path).read().splitlines()[2:]:
        p = line.split("\t")
        try:
            v = [np.nan if x.strip() == "INFINITE" else float(x) for x in p[:7]]
        except (ValueError, IndexError):
            continue
        rows[v[0]] = tuple(v[1:])
    return rows


def thermo(rung):
    """Stage 1b comparison with JANAF; writes data/bench_thermo_<rung>.csv (dft and exp per quantity and T)."""
    import pandas as pd
    out = []

    def add(q, T, dft, exp, unit):
        out.append({"rung": rung, "quantity": q, "T_K": T, "dft": dft, "exp": exp, "diff": dft - exp, "unit": unit})

    grung = rung if os.path.isdir(os.path.join(BENCH, "N2", "vib_" + rung)) else "pbe_d3"
    exp = pd.read_csv(os.path.join(DATA, "benchmark_exp.csv"))
    g, modes = {}, {}
    for mol in GAS:
        try:
            g[mol], modes[mol] = gas(mol, grung)
        except FileNotFoundError:
            print("no vib run for", mol, grung)
    for mol, e in modes.items():   # harmonic frequencies and ZPE against experiment
        from ase import units
        harm = exp[(exp.system == mol) & exp.quantity.str.contains("harmonic", na=False)].value.dropna().astype(float)
        for k, w in enumerate(sorted(harm)):
            add("%s harmonic mode %d" % (mol, k + 1), 0, sorted(e.real / units.invcm)[-len(harm):][k], w, "cm-1")
        z = exp[(exp.system == mol) & exp.quantity.str.startswith("ZPE", na=False)]
        if len(z):
            zv, unit = float(z.value.iloc[0]), z.unit.iloc[0]
            zev = zv * units.invcm if unit == "cm-1" else zv * units.kcal / units.mol
            add("%s ZPE" % mol, 0, g[mol].get_ZPE_correction(), zev, "eV")
    gibbs = lambda m, T: g[m].get_gibbs_energy(T, 1e5, verbose=False) if T > 0 else \
        g[m].potentialenergy + g[m].get_ZPE_correction()
    temps = np.concatenate([[0.0], T_GRID])
    if all(m in g for m in ("N2", "H2", "NH3")):
        j = janaf("NH3")
        for T in temps:
            add("N2 + 3 H2 -> 2 NH3, Delta_r G", T, 2 * gibbs("NH3", T) - gibbs("N2", T) - 3 * gibbs("H2", T),
                2 * j[T][5] / EV, "eV")
    co = {}
    for system in SOLID:
        try:
            co[system] = solid(system, rung, temps)
        except FileNotFoundError:
            print("no phonon run for", system, rung)
    jco = janaf("Co")
    i298 = list(temps).index(298.15)
    h = {sy: co[sy][0] + co[sy][1] + temps * co[sy][2] for sy in ("Co_hcp", "Co_fcc") if sy in co}   # E0 + U_vib
    for system in h:
        s, cv = co[system][2], co[system][3]
        href = h["Co_hcp"][i298] if "Co_hcp" in h else h[system][i298]   # JANAF: H - H(hcp, 298.15 K)
        for k, T in enumerate(temps):
            if T == 0 or T not in jco or (system == "Co_hcp") != (T < 700):   # JANAF: hcp below 700 K, fcc above
                continue
            add("Co S", T, s[k] * EV * 1000, jco[T][1], "J/(K mol)")
            add("Co Cv (exp: Cp)", T, cv[k], jco[T][0], "J/(K mol)")
            add("Co H-H298", T, (h[system][k] - href) * EV, jco[T][3], "kJ/mol")
            # mu_Co(T) - H298 (= G - H298): the error a phonon-only mu_Co would carry into Delta G_f(T)
            add("Co G-H298", T, (h[system][k] - href - T * s[k]) * EV, -T * jco[T][2] / 1000, "kJ/mol")
    if "Co_hcp" in co and "Co_fcc" in co:
        dg = (co["Co_fcc"][0] + co["Co_fcc"][1]) - (co["Co_hcp"][0] + co["Co_hcp"][1])
        add("Co G(fcc) - G(hcp) at 0 K, ZPE included", 0, dg[0], np.nan, "eV/atom")
        cross = [temps[k - 1] + dg[k - 1] / (dg[k - 1] - dg[k]) * (temps[k] - temps[k - 1])
                 for k in range(1, len(temps)) if dg[k - 1] > 0 >= dg[k]]       # linear between grid points
        add("Co hcp -> fcc temperature", 0, cross[0] if cross else np.nan, 700.0, "K")
    if "CoO" in co and "Co_hcp" in co and "H2" in g and "H2O" in g:
        jcoo, jh2o = janaf("CoO"), janaf("H2O")
        for k, T in enumerate(temps):
            gco = min(co[s][0] + co[s][1][k] for s in ("Co_hcp", "Co_fcc") if s in co)
            dft = co["CoO"][0] + co["CoO"][1][k] + gibbs("H2", T) - gco - gibbs("H2O", T)
            add("Co + H2O -> CoO + H2, Delta_r G", T, dft, (jcoo[T][5] - jh2o[T][5]) / EV, "eV")
    df = pd.DataFrame(out)
    path = os.path.join(DATA, "bench_thermo_%s.csv" % rung)
    df.to_csv(path, index=False, float_format="%.5g")
    with pd.option_context("display.width", 160, "display.max_rows", 200):
        print(df.drop(columns="rung").to_string(index=False))
    print("->", os.path.relpath(path, os.path.dirname(DATA)))


# ---------------------------------------------------------------- stage 1: 0 K comparison with experiment
RUNGS = ("pbe_d3", "pbe") + tuple("u%d_d3" % u for u in U_VALUES)
KCAL = 4.184 / EV                                # eV per kcal/mol


def exp_value(system, quantity, T=None):
    """(value, row number) from data/benchmark_exp.csv; secondary comparison rows are skipped."""
    import pandas as pd
    d = pd.read_csv(os.path.join(DATA, "benchmark_exp.csv"), dtype={"T_K": str})
    r = d[(d.system == system) & (d.quantity == quantity) & ~d.note.fillna("").str.contains("secondary comparison")]
    if T is not None:
        r = r[pd.to_numeric(r.T_K, errors="coerce") == T]
    assert len(r) == 1, (system, quantity, T, len(r))
    return float(r.value.iloc[0]), int(r.index[0])


def stage1_run(system, rung):
    """Final structure, energy (eV), total moment (muB/cell) and per-site moments of a finished stage-1 run, or
    None. The isolated Co atom has no D3 energy (one atom, images 15 A apart), so pbe serves pbe_d3; U does not act
    on the molecules, so pbe_d3 serves the +U rungs."""
    if system == "Co_atom" and rung == "pbe_d3":
        rung = "pbe"
    if system in GAS and rung.startswith("u"):
        rung = "pbe_d3"
    path = stage1_dir(system, rung)
    if not finished(path):
        return None
    out = open(os.path.join(path, "relax.out")).read()
    if "Maximum CPU time exceeded" in out or not re.search(r"(?m)^!", out):  # stopped at max_seconds, SCF unconverged
        return None
    tot = re.findall(r"total magnetization\s*=\s*(-?[\d.]+)", out)
    site = out.rsplit("Magnetic moment per site", 1)[-1] if "Magnetic moment per site" in out else ""
    return dict(atoms=final(path), mtot=float(tot[-1]) if tot else 0.0,
                site=[float(m) for m in re.findall(r"magn=\s*(-?[\d.]+)", site.split("\n\n")[0])])


def angle(p, i, j, k):
    u, v = p[i] - p[j], p[k] - p[j]
    return np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))


def hp_u():
    """Linear-response U (eV) of Co1, Co2, or None. hp.x 7.1 writes the table to pw.Hubbard_parameters.dat, not to
    hp.out (site, type, label, spin, new_type, new_label, U)."""
    f = os.path.join(BENCH, "CoO", "hp", "pw.Hubbard_parameters.dat")
    if not os.path.exists(f):
        return None
    tab = open(f).read().split("Hubbard U parameters", 1)[-1].split("chi0 matrix", 1)[0]
    return [float(x) for x in re.findall(r"(?m)^\s*\d+\s+\d+\s+Co\d\s+-?\d+\s+\d+\s+Co\d\s+(-?[\d.]+)\s*$", tab)]


def stage1():
    """0 K comparison of every finished stage-1 run with data/benchmark_exp.csv -> data/bench_stage1.csv.
    DFT energies are electronic (no ZPE). Where the experiment is a 0 K enthalpy, the experimental ZPE of the gas
    molecules is taken out of it (benchmark_exp.csv); the ZPE of the solids is not known before stage 1b, so the
    cohesive energy and the CoO reaction still contain it (a few hundredths of an eV, noted per row). Lattice
    constants are compared with room-temperature values (thermal expansion of a few 0.1 %)."""
    import pandas as pd
    from ase.units import invcm
    rows = []

    def add(quantity, system, rung, dft, exp, unit, note=""):
        e, i = exp if isinstance(exp, tuple) else (exp, None)
        rows.append(dict(quantity=quantity, system=system, rung=rung, dft=dft, exp=e, diff=dft - e
                         if e is not None and dft is not None else None, unit=unit, exp_row=i, note=note))

    zpe = {"N2": exp_value("N2", "ZPE")[0] * invcm, "H2": exp_value("H2", "ZPE")[0] * invcm,
           "H2O": exp_value("H2O", "ZPE (best estimate)")[0] * KCAL,
           "NH3": exp_value("NH3", "ZPE (best estimate)")[0] * KCAL}                       # eV
    hf0 = {s: exp_value(s + ("_g" if s != "CoO" else "_cr"), "ΔfH°", 0)[0] / EV for s in ("H2O", "NH3", "CoO")}
    for rung in RUNGS:
        r = {s: stage1_run(s, rung) for s in ("Co_hcp", "Co_fcc", "Co_atom", "CoO", "N2", "H2", "NH3", "H2O")}
        hcp, fcc, atom, coo_, gas_ = r["Co_hcp"], r["Co_fcc"], r["Co_atom"], r["CoO"], r
        if hcp:
            a, c = hcp["atoms"].cell.cellpar()[[0, 2]]
            add("a", "Co_hcp", rung, a, exp_value("Co_hcp", "lattice constant a"), "A", "exp at 293 K")
            add("c", "Co_hcp", rung, c, exp_value("Co_hcp", "lattice constant c"), "A", "exp at 293 K")
            add("c/a", "Co_hcp", rung, c / a, exp_value("Co_hcp", "c/a"), "-", "exp at 293 K")
            add("moment per Co", "Co_hcp", rung, hcp["mtot"] / 2, exp_value("Co_hcp", "magnetic moment per atom"),
                "muB", "DFT spin only; exp includes the orbital moment")
        if fcc:
            add("a", "Co_fcc", rung, (4 * fcc["atoms"].get_volume()) ** (1 / 3),
                exp_value("Co_fcc", "lattice constant a", 293), "A", "exp at 293 K (metastable fcc)")
        if hcp and fcc:
            add("E(fcc) - E(hcp)", "Co", rung, 1000 * (fcc["atoms"].get_potential_energy()
                                                         - hcp["atoms"].get_potential_energy() / 2),
                1000 * exp_value("Co_cr", "hcp→fcc transition enthalpy")[0] / EV, "meV/Co",
                "exp: transition enthalpy at 700 K; sign is the test")
        if hcp and atom:
            add("cohesive energy", "Co", rung, atom["atoms"].get_potential_energy()
                - hcp["atoms"].get_potential_energy() / 2, exp_value("Co_g", "ΔfH°", 0)[0] / EV, "eV/Co",
                "exp is DeltasubH(0 K) = E_coh - ZPE(solid): exp E_coh is larger by ZPE(Co) (stage 1b)")
        if coo_:
            add("a", "CoO", rung, (2 * coo_["atoms"].get_volume()) ** (1 / 3), exp_value("CoO_cr", "lattice constant a"),
                "A", "exp at 299 K (cubic, near T_N)")
            if coo_["site"]:
                add("|moment| per Co", "CoO", rung, float(np.mean(np.abs(coo_["site"][:2]))), None, "muB",
                    "integrated in QE's atomic sphere; exp not confirmed in benchmark_exp.csv")
        if coo_ and hcp and gas_["H2"] and gas_["H2O"]:
            de = (coo_["atoms"].get_potential_energy() / 2 + gas_["H2"]["atoms"].get_potential_energy()
                  - hcp["atoms"].get_potential_energy() / 2 - gas_["H2O"]["atoms"].get_potential_energy())
            add("Co + H2O -> CoO + H2", "reaction", rung, de, hf0["CoO"] - hf0["H2O"] - (zpe["H2"] - zpe["H2O"]),
                "eV", "exp: DeltarH(0 K) minus gas ZPE (%.3f eV); solid ZPE difference still in"
                % (zpe["H2"] - zpe["H2O"]))
        if all(gas_[m] for m in ("N2", "H2", "NH3")):
            e = {m: gas_[m]["atoms"].get_potential_energy() for m in ("N2", "H2", "NH3")}
            dzpe = 2 * zpe["NH3"] - zpe["N2"] - 3 * zpe["H2"]
            add("N2 + 3 H2 -> 2 NH3", "reaction", rung, 2 * e["NH3"] - e["N2"] - 3 * e["H2"], 2 * hf0["NH3"] - dzpe,
                "eV", "exp: DeltarH(0 K) minus ZPE difference (%.3f eV)" % dzpe)
        if rung in ("pbe_d3", "pbe"):            # molecular geometries
            for m, quantity, sysq, ij in (("N2", "re", "N2", (0, 1)), ("H2", "re", "H2", (0, 1)),
                                          ("H2O", "rOH (re)", "H2O", (0, 1)), ("NH3", "rNH", "NH3", (0, 1))):
                if gas_[m]:
                    p = gas_[m]["atoms"].positions
                    add(quantity, sysq, rung, float(np.linalg.norm(p[ij[0]] - p[ij[1]])), exp_value(sysq, quantity), "A")
            for m, quantity, ijk in (("H2O", "aHOH (equilibrium)", (1, 0, 2)), ("NH3", "aHNH", (1, 0, 2))):
                if gas_[m]:
                    add(quantity, m, rung, angle(gas_[m]["atoms"].positions, *ijk), exp_value(m, quantity), "deg")
    u = hp_u()
    if u:
        add("U linear response (Co1, Co2 mean)", "CoO", "hp", float(np.mean(u)), None, "eV", "hp.x at the PBE ground state")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "bench_stage1.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 200)
    piv = df.pivot_table(index=["system", "quantity", "unit"], columns="rung", values="dft", aggfunc="first")
    piv = piv[[c for c in RUNGS + ("hp",) if c in piv.columns]]
    piv.insert(0, "exp", df.groupby(["system", "quantity", "unit"]).exp.first())
    print(piv.round(4).to_string())
    print("-> data/bench_stage1.csv (%d rows)" % len(df))


# ---- checks after the stage-1 first pass (paper/stability_plan.md, "R0 stage 1, first pass") ----

CHECK = os.path.join(BENCH, "check")
CUTOFFS = ((40, 400), (60, 480), (80, 640))     # Ry (ecutwfc, ecutrho); stage 1: 40/200
RES_CUT = "NTASKS=8\nMEM=10G\nHOURS=4\n"         # 15 A box at ecutrho 640: FFT grid ~240^3 (6.6x that of 200 Ry)
BOX_ATOM = (15.0, 15.5, 16.0)                   # A, orthorhombic: no cubic d degeneracy left for the fixed occupations
DEGAUSS_ATOM = (0.002, 0.0005)                  # Ry, Gaussian; stage 1 used 0.01 (-TS = -0.23 eV)
RES_ATOM = "NTASKS=4\nMEM=5G\nHOURS=3\n"       # orthorhombic box: pw.x estimates 3.11 GB
# U ramp for a symmetry-broken atom (Meredig et al., PRB 82, 195128 (2010)): stage 1 PBE+U with a seeded, integer
# minority d occupation; stage 2 (post.sh) PBE from its density. Philipsen & Baerends, PRB 54, 5326 (1996): the
# nonspherical GGA atom is up to 0.7 eV lower for Co, fractional occupations do not matter.
U_RAMP = 4.0                                    # eV, Co 3d, 'atomic' projectors (ortho-atomic aborts at Gamma in 7.1)
RAMP_MINORITY = {"d2": (0, 0, 0, 1, 1),         # starting_ns_eigenvalue, spin down, ascending: 3d7 4s2-like (4F)
                 "d3": (0, 0, 1, 1, 1)}         # 3d8 4s1-like; aufbau in stage 2 decides the final configuration
RES_RAMP = "NTASKS=4\nMEM=5G\nHOURS=4\n"       # two pw.x runs; stage 2 has max_seconds 5400


def checks():
    """-> dft/runs/bench/check/<name>, list in dft/bench_checks.txt. Each starts from the stage-1 input it checks
    (same settings, only the change named here):
    - <mol>_<wfc>_<rho> (N2, H2, NH3, H2O; PBE relax from the g2 geometry): stage 1 gives bonds 0.005-0.02 A longer
      than experiment at 40/200 Ry. 40/400 changes only the density cutoff. Bonds that stay at 80/640 are not a
      cutoff problem: then the comparison is with all-electron PBE bond lengths (functional vs GBRV H potential).
    - CoO_pbe_d3_from_pbe: PBE-D3 vc-relax from the final PBE cell. From the same cubic start, stage-1 PBE-D3 ends at
      38.6 A^3 per 2 CoO and PBE at 36.8 (D3 should contract, not expand); both rhombohedrally distorted (alpha 30.4
      and 29.5 deg, cubic 33.6), similar moments. Two minima (orbital order) or a stuck BFGS: the run tells which
      is lower. Its first SCF is the PBE-D3 single point at the PBE cell.
    - Co_atom_fixed: PBE atom with integer occupations (fixed, tot_magnetization 3, nosym) in an orthorhombic box,
      so the d shell can lose its spherical symmetry. Stage 1 used Gaussian smearing (fractional, spherical d
      occupations), which puts the atom too high and the cohesive energy too large. First run (26928680): SCF
      sloshes at 0.01-0.03 Ry after 512 iterations.
    - Co_atom_g<degauss>: as Co_atom_fixed, but Gaussian smearing with a small width (DEGAUSS_ATOM) instead of fixed
      occupations, to damp the sloshing. Energy at sigma -> 0: (E + F)/2 = F + TS/2 (Gaussian). If the d shell
      stays spherical, this only removes the smearing error of stage 1 (0.01 Ry); if it breaks symmetry (integer d
      occupations), the energy drops further.
    - Co_atom_ramp_<d2|d3>: U ramp to a symmetry-broken atom. relax.in: PBE+U (U_RAMP, 'atomic' projectors),
      Gaussian 0.0005 Ry, minority 3d occupation-matrix eigenvalues seeded to 2 or 3 occupied orbitals
      (starting_ns_eigenvalue), conv_thr 1e-6, 300 iterations at most. post.sh: stage2.in = Co_atom_g0005 with
      startingpot 'file' (U = 0 from the broken-symmetry density) -> stage2.out. Compared with Co_atom_g0005,
      which starts from the spherical atomic density with the same settings."""
    runs = []

    def add(name, text, checks, start, **kw):
        path = os.path.join(CHECK, name)
        write(path, text, {"system": name, "rung": "check", "checks": checks, "start": start,
                           "stage": "R0 stage 1 checks"}, **kw)
        runs.append(path)

    for mol in ("N2", "H2", "NH3", "H2O"):
        base = open(os.path.join(BENCH, mol, "pbe", "relax.in")).read()
        for wfc, rho in CUTOFFS:
            text = re.sub(r"ecutrho = \S+", "ecutrho = %d" % rho, re.sub(r"ecutwfc = \S+", "ecutwfc = %d" % wfc, base))
            add("%s_%d_%d" % (mol, wfc, rho), text, "%s/pbe" % mol, "ASE g2 geometry (experimental)",
                resources=RES_CUT)
    base = open(os.path.join(BENCH, "CoO", "pbe_d3", "relax.in")).read()
    add("CoO_pbe_d3_from_pbe", place(base, final(os.path.join(BENCH, "CoO", "pbe")), labels_of(base)),
        "CoO/pbe_d3", "final cell and positions of CoO/pbe", resources=RES_COO)
    base = open(os.path.join(BENCH, "Co_atom", "pbe", "relax.in")).read()
    text = re.sub(r"(?m)^\s*(smearing|degauss) = .*\n", "", base).replace("'smearing'", "'fixed'")
    add("Co_atom_fixed", place(text, Atoms("Co", positions=[np.array(BOX_ATOM) / 2], cell=BOX_ATOM), ["Co"]),
        "Co_atom/pbe", "isolated atom, box %.1f x %.1f x %.1f A, integer occupations" % BOX_ATOM)
    atom = place(base, Atoms("Co", positions=[np.array(BOX_ATOM) / 2], cell=BOX_ATOM), ["Co"])
    for sigma in DEGAUSS_ATOM:
        add("Co_atom_g%s" % ("%g" % sigma).replace("0.", ""), re.sub(r"degauss = \S+", "degauss = %g" % sigma, atom),
            "Co_atom/pbe", "isolated atom, box %.1f x %.1f x %.1f A, Gaussian %g Ry" % (BOX_ATOM + (sigma,)),
            resources=RES_ATOM)
    atom_g = re.sub(r"degauss = \S+", "degauss = %g" % DEGAUSS_ATOM[-1], atom)
    stage2 = re.sub(r"max_seconds = \d+", "max_seconds = 5400",
                    re.sub(r"(?m)^(&ELECTRONS\n)", r"\g<1>  startingpot = 'file'\n", atom_g))
    for name, minority in RAMP_MINORITY.items():
        ns = "".join("  starting_ns_eigenvalue(%d,1,1) = 1.0\n" % (m + 1) for m in range(5)) + "".join(
            "  starting_ns_eigenvalue(%d,2,1) = %.1f\n" % (m + 1, x) for m, x in enumerate(minority))
        stage1 = re.sub(r"(?m)^(\s*nspin = 2\n)", lambda m: m.group(1) + ns, atom_g)
        stage1 = re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = 1.0d-6", stage1)
        stage1 = re.sub(r"electron_maxstep = \d+", "electron_maxstep = 300", stage1)
        stage1 = stage1.rstrip("\n") + "\n\nHUBBARD (atomic)\n  U Co-3d %g\n" % U_RAMP
        add("Co_atom_ramp_" + name, stage1, "Co_atom/pbe",
            "U ramp: PBE+U %g eV seeded %s minority, then PBE (stage2.out) from that density, Gaussian %g Ry"
            % (U_RAMP, name, DEGAUSS_ATOM[-1]), resources=RES_RAMP,
            post="mpirun pw.x -nk 2 -in stage2.in > stage2.out\n", files={"stage2.in": stage2})
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "bench_checks.txt"), "w").write("\n".join(rel) + "\n")
    print("R0 stage-1 checks: %d run directories (dft/bench_checks.txt)" % len(rel))


def checks_report():
    """Analysis of the finished checks -> data/bench_checks.csv. Cutoff: bonds, angles and N2 + 3 H2 -> 2 NH3 per
    cutoff (40/200 is the stage-1 PBE run), against experiment. CoO: energy at the first SCF (PBE-D3 at the PBE cell)
    and at the end, against the stage-1 PBE-D3 end. Co atom: fixed and small-smearing runs against stage 1, all at
    sigma -> 0, with the cohesive energy; the U-ramp atoms from stage2.out."""
    import pandas as pd
    from ase.units import Ry
    rows = []

    def add(check, quantity, setting, dft, ref, unit, note=""):
        rows.append(dict(check=check, quantity=quantity, setting=setting, dft=dft, ref=ref,
                         diff=None if dft is None or ref is None else dft - ref, unit=unit, note=note))

    def path_of(mol, cut):
        return os.path.join(BENCH, mol, "pbe") if cut == (40, 200) else os.path.join(CHECK, "%s_%d_%d" % (mol, *cut))

    zpe = {"N2": exp_value("N2", "ZPE")[0] * 1.239842e-4, "H2": exp_value("H2", "ZPE")[0] * 1.239842e-4,
           "NH3": exp_value("NH3", "ZPE (best estimate)")[0] * KCAL}                    # eV (cm-1 -> eV)
    dzpe = 2 * zpe["NH3"] - zpe["N2"] - 3 * zpe["H2"]
    hf_nh3 = exp_value("NH3_g", "ΔfH°", 0)[0] / EV
    for cut in ((40, 200),) + CUTOFFS:
        setting = "%d/%d Ry" % cut
        at = {m: final(path_of(m, cut)) for m in ("N2", "H2", "NH3", "H2O") if finished(path_of(m, cut))}
        for m, q, ij in (("N2", "re", (0, 1)), ("H2", "re", (0, 1)), ("H2O", "rOH (re)", (0, 1)), ("NH3", "rNH", (0, 1))):
            if m in at:
                p = at[m].positions
                add("cutoff", "%s %s" % (m, q), setting, float(np.linalg.norm(p[ij[0]] - p[ij[1]])), exp_value(m, q)[0],
                    "A", "PBE; ref: experiment")
        for m, q, ijk in (("H2O", "aHOH (equilibrium)", (1, 0, 2)), ("NH3", "aHNH", (1, 0, 2))):
            if m in at:
                add("cutoff", "%s %s" % (m, q), setting, angle(at[m].positions, *ijk), exp_value(m, q)[0], "deg",
                    "PBE; ref: experiment")
        if all(m in at for m in ("N2", "H2", "NH3")):
            e = {m: at[m].get_potential_energy() for m in ("N2", "H2", "NH3")}
            add("cutoff", "N2 + 3 H2 -> 2 NH3", setting, 2 * e["NH3"] - e["N2"] - 3 * e["H2"], 2 * hf_nh3 - dzpe, "eV",
                "PBE; ref: DeltarH(0 K) minus ZPE difference")
    path = os.path.join(CHECK, "CoO_pbe_d3_from_pbe")
    if finished(path):
        out = open(os.path.join(path, "relax.out")).read()
        e = [float(x) * Ry for x in re.findall(r"(?m)^!\s+total energy\s+=\s+(-?[\d.]+) Ry", out)]
        ref = final(stage1_dir("CoO", "pbe_d3"))
        end = final(path)
        add("CoO", "E first SCF (PBE cell) - E stage-1 end", "PBE-D3", e[0] - ref.get_potential_energy(), None, "eV/2 CoO")
        add("CoO", "E end - E stage-1 end", "PBE-D3", end.get_potential_energy() - ref.get_potential_energy(), None,
            "eV/2 CoO", "negative: the stage-1 PBE-D3 run is not the lowest minimum")
        for name, a in (("check end", end), ("stage-1 end", ref)):
            add("CoO", "volume (%s)" % name, "PBE-D3", a.get_volume(), None, "A^3/2 CoO")
            add("CoO", "cell angle (%s)" % name, "PBE-D3", a.cell.cellpar()[3], 33.557, "deg", "ref: cubic AFM-II cell")
    def atom_e0(path, out="relax.out"):
        """(F, E(sigma -> 0) = F + TS/2 for Gaussian smearing, last SCF accuracy in eV); F alone for fixed
        occupations. QE stops at electron_maxstep with scf_must_converge false and still reports convergence."""
        f = final(path, out).get_potential_energy()
        out = open(os.path.join(path, out)).read()
        ts = re.findall(r"smearing contrib\. \(-TS\)\s+=\s+(-?[\d.]+) Ry", out)
        acc = re.findall(r"estimated scf accuracy\s+<\s+([\d.Ee+-]+) Ry", out)
        return f, f - float(ts[-1]) * Ry / 2 if ts else f, float(acc[-1]) * Ry if acc else None

    hcp = stage1_run("Co_hcp", "pbe")
    sub = exp_value("Co_g", "ΔfH°", 0)[0] / EV
    _, e0_sm, _ = atom_e0(stage1_dir("Co_atom", "pbe"))
    add("Co atom", "E(sigma->0) - F", "PBE, stage 1 (0.01 Ry, cubic box)", e0_sm - final(stage1_dir("Co_atom", "pbe"))
        .get_potential_energy(), None, "eV", "smearing correction of the stage-1 atom")
    atoms = [("Co_atom_fixed", "fixed", "relax.out")] + [
        ("Co_atom_g%s" % ("%g" % g).replace("0.", ""), "Gaussian %g Ry" % g, "relax.out") for g in DEGAUSS_ATOM] + [
        ("Co_atom_ramp_" + k, "U ramp %s, Gaussian %g Ry" % (k, DEGAUSS_ATOM[-1]), "stage2.out") for k in RAMP_MINORITY]
    for name, label, out in atoms:
        path = os.path.join(CHECK, name)
        if not finished(path, out):
            continue
        f, e0, acc = atom_e0(path, out)
        # scf_must_converge = .false.: a run that stops at electron_maxstep still prints "convergence has been
        # achieved", so flag it by the last SCF accuracy (1e-6 eV ~ 1e-7 Ry, far above conv_thr 1e-10 Ry)
        bad = "; SCF NOT converged, do not use" if acc is None or acc > 1e-6 else ""
        add("Co atom", "E(sigma->0) - E(sigma->0) stage 1", "PBE, %s" % label, e0 - e0_sm, None, "eV",
            "negative: stage 1 puts the atom too high" + bad)
        add("Co atom", "last SCF accuracy", "PBE, %s" % label, acc, None, "eV", "conv_thr 1e-10 Ry" + bad)
        if hcp:
            add("Co atom", "cohesive energy", "PBE, %s" % label, e0 - hcp["atoms"].get_potential_energy() / 2, sub,
                "eV/Co", "ref: DeltasubH(0 K)" + bad)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "bench_checks.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 200)
    print(df.round(4).to_string(index=False))
    print("-> data/bench_checks.csv (%d rows)" % len(df))


# ---------------------------------------------------------------- stage 2: HSE06-D3 single points at PBE-D3 geometries
# Method (user, 2026-12-03): HSE06-D3//PBE-D3, no +U. QE 7.1 maps input_dft 'hse' to the D3(BJ) HSE06 parameters
# (dftd3_xc in dft-d3/dftd3_qe.f90). Solids: HSE at a coarser k mesh, Fock q mesh half of it, plus a k correction from
# PBE-D3 at the same geometry, E_HSE(dense) ~ E_HSE(k) + E_PBE-D3(dense) - E_PBE-D3(k): post.sh runs both PBE-D3 SCFs
# (pbe_khse.in, pbe_kdense.in; D3 cancels in the difference). The "!" energy of the HSE run itself is PBE with HSE06-D3
# parameters, not PBE-D3. No forces on the solids (EXX forces with USPP at k points: not needed, not tested).
HSE_MESH = {"Co_hcp": ((8, 8, 6), (4, 4, 3)), "Co_fcc": ((8, 8, 8), (4, 4, 4)), "CoO": ((4, 4, 4), (2, 2, 2))}
# EXX buffer ~ (k grid points) x 2 spins x bands x EXX FFT grid x 16 B per pool, held by each of the 2 spin pools:
# hcp 4.8 GB, fcc 1.7 GB per pool (MaxRSS 10 / 4.6 GB). CoO: the skewed rhombohedral AFM cell needs a 45^3 EXX grid;
# 6x6x6 / q 3x3x3 needed 17.6 GB per pool (OUT_OF_MEMORY at 24 GB, job 26947705, 2026-12-03) and ~4x the hcp time
# per EXX step; 4x4x4 / q 2x2x2: ~5 GB per pool.
RES_HSE = {"Co_hcp": "NTASKS=16\nMEM=24G\nHOURS=8\n", "Co_fcc": "NTASKS=16\nMEM=16G\nHOURS=8\n",
           "CoO": "NTASKS=16\nMEM=24G\nHOURS=8\n"}
RES_HSE_MOL = "NTASKS=4\nMEM=4G\nHOURS=2\n"      # N2/hse_d3_test: 2 min on 4 cores, 1.2 GB
RES_HSE_ATOM = "NTASKS=4\nMEM=8G\nHOURS=8\n"     # U ramp (5-7 min), then HSE (hse.in, max_seconds 26000);
# the PBE stage alone took 27-34 min in the ramp checks (stage2.out)
HSE_CONV = "1.0d-8"                             # Ry, solids: also the EXX outer-loop threshold
POST_KCORR = """# k correction: PBE-D3 SCF at the HSE k mesh and at the stage-1 mesh, same geometry
for f in pbe_khse.in pbe_kdense.in; do
    o=${f%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in pbe_khse.in pbe_kdense.in; do grep -q "convergence has been achieved" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def stage2_inputs():
    """R0 stage 2 -> dft/runs/bench/<system>/hse_d3 (Co atom: hse_d3_ramp_<d2|d3>), list in dft/bench_r0_stage2.txt.
    - Co_hcp, Co_fcc, CoO: the stage-1 PBE-D3 input (S0 bulk runs for the metal) as an SCF at its final structure,
      HSE06 at HSE_MESH, conv_thr HSE_CONV; post.sh: the two PBE-D3 SCFs of the k correction.
    - N2, H2, NH3, H2O: HSE06-D3 at the PBE-D3 geometry, Gamma, q 1x1x1, Martyna-Tuckerman as stage 1 (EXX with
      'mt' not tried before; N2/hse_d3_test used the slab settings).
    - Co atom: relax.in is the U ramp of check/Co_atom_ramp_<seed> (PBE+U, seeded minority 3d); post.sh: HSE06 from
      that density (hse.in = the ramp's stage2.in with input_dft 'hse'). pw.x first reconverges PBE from the seeded
      density, then the EXX loop: two seeds, because HSE may favour another 3d occupation than PBE (3d7 4s2 vs 3d8 4s1).
    Note: step.py counts a single point as done when "convergence has been achieved" appears, which the PBE stage of
    an HSE run prints; stage2() needs "EXX self-consistency reached"."""
    runs = []

    def add(system, rung, text, start, **kw):
        path = os.path.join(BENCH, system, rung)
        write(path, text, {"system": system, "rung": rung, "start": start, "stage": "R0 stage 2"}, **kw)
        runs.append(path)

    for system, (k, nq) in HSE_MESH.items():
        src = stage1_dir(system, "pbe_d3")
        template = open(os.path.join(src, "relax.in")).read()
        atoms, labels = final(src), labels_of(template)
        dense = tuple(int(x) for x in re.search(r"K_POINTS automatic\n\s*(\d+) (\d+) (\d+)", template).groups())
        hse = with_hse(with_structure(template, atoms, labels, kpts=k), nq)
        hse = re.sub(r"(?m)^\s*tprnfor = .*\n", "", hse)
        hse = re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = " + HSE_CONV, hse)
        files = {"pbe_khse.in": with_structure(template, atoms, labels, kpts=k),
                 "pbe_kdense.in": with_structure(template, atoms, labels, kpts=dense)}
        add(system, "hse_d3", hse, "PBE-D3 structure of %s; HSE k %s, q %s; PBE-D3 k correction to %s" % (
            os.path.relpath(src, ROOT), "x".join(map(str, k)), "x".join(map(str, nq)), "x".join(map(str, dense))),
            resources=RES_HSE[system], post=POST_KCORR, files=files)
    for mol in GAS:
        src = stage1_dir(mol, "pbe_d3")
        template = open(os.path.join(src, "relax.in")).read()
        add(mol, "hse_d3", with_hse(with_structure(template, final(src), labels_of(template))),
            "PBE-D3 geometry of %s" % os.path.relpath(src, ROOT), resources=RES_HSE_MOL)
    for seed in RAMP_MINORITY:
        src = os.path.join(CHECK, "Co_atom_ramp_" + seed)
        hse = with_hse(open(os.path.join(src, "stage2.in")).read())
        hse = re.sub(r"max_seconds = \d+", "max_seconds = 26000", hse)
        add("Co_atom", "hse_d3_ramp_" + seed, open(os.path.join(src, "relax.in")).read(),
            "U ramp of %s, then HSE06 from that density (hse.out); D3 of one atom is zero" % os.path.relpath(src, ROOT),
            resources=RES_HSE_ATOM, post="mpirun pw.x -nk 2 -in hse.in > hse.out\n", files={"hse.in": hse})
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "bench_r0_stage2.txt"), "w").write("\n".join(rel) + "\n")
    print("R0 stage 2: %d run directories (dft/bench_r0_stage2.txt)" % len(rel))


# ------------------------------------------- stage 2 NC: SG15 ONCV norm-conserving pseudopotentials for HSE06 (12-04)
# Why (user decision 2026-12-04): the GBRV-USPP HSE06 energies were inconsistent. Fock energy per Co at the first EXX
# step (PBE orbitals): atom -4.65, hcp -6.19, fcc -6.20 Ry; fcc - hcp = -748 meV/Co, E_coh 26 eV. GBRV has a nonlinear
# core correction (pw.x: "not consistent with hybrid XC"), and the USPP augmentation of the Fock pair densities was cut
# at ecutfock = min(ecutrho, 4 ecutwfc) = 160 < ecutrho 200 Ry.
# SG15 ONCV v1.2 (Schlipf & Gygi, Comput. Phys. Commun. 196, 36 (2015); quantum-simulation.org, local copy
# dft/pseudo_sg15): norm-conserving, core_correction F, Co with 3s3p semicore (17 e). The files carry no
# pseudo-wavefunctions (number_of_wfc 0): pw.x starts from random wavefunctions, and Hubbard projectors (the U-ramp
# route of the Co atom) are not available; the Co atom with SG15 is left open.
# ecutrho = 4 ecutwfc (NC), so ecutfock defaults to ecutrho: no truncated pair densities.
PSEUDO_NC_DIR = "~/sac_dft/pseudo_sg15"
PSEUDO_NC = {"Co": "Co_ONCV_PBE-1.2.upf", "O": "O_ONCV_PBE-1.2.upf", "N": "N_ONCV_PBE-1.2.upf",
             "H": "H_ONCV_PBE-1.2.upf", "C": "C_ONCV_PBE-1.2.upf"}      # C: graphene sites (dft/hse_sites.py)
NC_ECUTS = (60, 80, 100, 120)                   # Ry ecutwfc, cutoff test (PBE-D3, stage-1 geometries)
# HSE probe: fcc and hcp at a coarse k mesh with SG15. With consistent exchange, E_HSE - E_PBE per Co must agree in fcc
# and hcp to well below 0.1 eV (GBRV: 0.77 eV apart); also gives the cost per EXX step for the full runs.
NC_PROBE = {"Co_fcc": ((4, 4, 4), (2, 2, 2)), "Co_hcp": ((4, 4, 2), (2, 2, 2))}
NC_PROBE_ECUT = 80
RES_NC_ECUT = {"Co_hcp": "NTASKS=8\nMEM=8G\nHOURS=3\n", "Co_fcc": "NTASKS=8\nMEM=8G\nHOURS=3\n",
               "CoO": "NTASKS=8\nMEM=12G\nHOURS=4\n"}
RES_NC_ECUT_MOL = "NTASKS=8\nMEM=12G\nHOURS=4\n"   # 15 A box at 120/480 Ry: ~200^3 FFT grid
RES_NC_PROBE = "NTASKS=16\nMEM=16G\nHOURS=6\n"
POST_NC_ECUT = """# cutoff test: the same SCF at the other cutoffs (e<ecutwfc>.in)
for f in e*.in; do
    o=${f%%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x %s-in "$f" > "$o"
done
for f in e*.in; do grep -q "convergence has been achieved" "${f%%.in}.out" && grep -q "JOB DONE" "${f%%.in}.out" || exit 1; done
"""


def with_nc(text, ecut):
    """The same input with SG15 ONCV pseudopotentials, ecutwfc = ecut, ecutrho = 4 ecut. Species labels keep their
    number (Co1, Co2); starting_magnetization is a fraction of the valence charge, which is the same (Co 17, O 6,
    N 5, H 1)."""
    text = re.sub(r"pseudo_dir = '[^']*'", "pseudo_dir = '%s'" % PSEUDO_NC_DIR, text)
    text = re.sub(r"ecutwfc = \S+", "ecutwfc = %d" % ecut, text)
    text = re.sub(r"ecutrho = \S+", "ecutrho = %d" % (4 * ecut), text)
    return re.sub(r"(?mi)^  (\S+)(\s+[\d.]+\s+)\S+\.upf[ \t]*$",
                  lambda m: "  %s%s%s" % (m.group(1), m.group(2), PSEUDO_NC[re.match(r"[A-Z][a-z]?", m.group(1))
                                                                              .group(0)]), text)


def nc_inputs():
    """SG15 tests -> dft/runs/bench/<system>/nc_ecut and Co_<fcc|hcp>/hse_d3_nc_probe, list in dft/bench_r0_nc.txt.
    - nc_ecut: PBE-D3 SCF at the stage-1 PBE-D3 structure (solids at the HSE k mesh) at NC_ECUTS; relax.in is the
      lowest cutoff, post.sh runs e<ecut>.in for the others. Forces printed: how far the USPP geometry is from an NC
      minimum.
    - hse_d3_nc_probe: HSE06-D3 at NC_PROBE_ECUT, NC_PROBE k/q mesh; post.sh: PBE-D3 at the probe mesh and at the dense
      stage-1 mesh (pbe_khse.in, pbe_kdense.in) with SG15."""
    runs = []

    def add(system, rung, text, start, **kw):
        path = os.path.join(BENCH, system, rung)
        write(path, text, {"system": system, "rung": rung, "start": start, "stage": "R0 stage 2 NC"}, **kw)
        runs.append(path)

    for system in list(HSE_MESH) + list(GAS):
        src = stage1_dir(system, "pbe_d3")
        template = open(os.path.join(src, "relax.in")).read()
        k = HSE_MESH[system][0] if system in HSE_MESH else None
        base = with_structure(template, final(src), labels_of(template), kpts=k)
        nk = "-nk 2 " if "nspin = 2" in base else ""
        add(system, "nc_ecut", with_nc(base, NC_ECUTS[0]), "PBE-D3 structure of %s, SG15, ecutwfc %s Ry" % (
            os.path.relpath(src, ROOT), "/".join(map(str, NC_ECUTS))),
            resources=RES_NC_ECUT.get(system, RES_NC_ECUT_MOL), post=POST_NC_ECUT % nk,
            files={"e%03d.in" % e: with_nc(base, e) for e in NC_ECUTS[1:]})
    for system, (k, nq) in NC_PROBE.items():
        src = stage1_dir(system, "pbe_d3")
        template = open(os.path.join(src, "relax.in")).read()
        atoms, labels = final(src), labels_of(template)
        dense = tuple(int(x) for x in re.search(r"K_POINTS automatic\n\s*(\d+) (\d+) (\d+)", template).groups())
        hse = with_hse(with_nc(with_structure(template, atoms, labels, kpts=k), NC_PROBE_ECUT), nq)
        hse = re.sub(r"(?m)^\s*tprnfor = .*\n", "", hse)
        hse = re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = " + HSE_CONV, hse)
        files = {"pbe_khse.in": with_nc(with_structure(template, atoms, labels, kpts=k), NC_PROBE_ECUT),
                 "pbe_kdense.in": with_nc(with_structure(template, atoms, labels, kpts=dense), NC_PROBE_ECUT)}
        add(system, "hse_d3_nc_probe", hse, "PBE-D3 structure of %s; SG15 %d Ry; HSE k %s, q %s" % (
            os.path.relpath(src, ROOT), NC_PROBE_ECUT, "x".join(map(str, k)), "x".join(map(str, nq))),
            resources=RES_NC_PROBE, post=POST_KCORR, files=files)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "bench_r0_nc.txt"), "w").write("\n".join(rel) + "\n")
    print("R0 stage 2 NC tests: %d run directories (dft/bench_r0_nc.txt)" % len(rel))


# ------------------------------------------- HSE probe diagnosis (12-04, dft/hse_probe_diag.py -> data/hse_probe_diag.csv)
# The probe's fcc - hcp gap (-267 meV/Co) splits into -73 at the first EXX iteration and -194 from the self-consistent
# EXX relaxation (fcc: one -0.23 eV step at EXX iteration 4). Tests, all SG15 80 Ry at the probe structures:
# - qk:   probe k mesh with q = k (probe q 2x2x2 gave q/k = 1/2 in fcc but 1 along c in hcp: not equivalent)
# - k6:   denser k at q/k = 1/2 in every direction (fcc 6x6x6/3x3x3, hcp 6x6x4/3x3x2); post.sh: PBE-D3 k correction
# - sm02: probe mesh, degauss 0.02 Ry (is the fcc step an occupation flip at the 8 irreducible k points?)
# - fsm:  probe mesh, fixed spin moment (tot_magnetization) per Co in DIAG_FSM: E_HSE(M) for fcc and hcp. Several
#         minima = several HSE solutions; a minimum below the free run = the free run is stuck. (A high-spin
#         starting_magnetization would not test this: pw.x converges PBE first, so EXX always starts from the PBE
#         moment.) relax.in is the first M, post.sh runs the others (fsm<100 M>.in).
DIAG_MESH = {"qk": {"Co_fcc": ((4, 4, 4), (4, 4, 4)), "Co_hcp": ((4, 4, 2), (4, 4, 2))},
             "k6": {"Co_fcc": ((6, 6, 6), (3, 3, 3)), "Co_hcp": ((6, 6, 4), (3, 3, 2))}}
DIAG_FSM = (1.5, 1.7, 1.9, 2.1)                 # muB per Co (PBE 1.60/1.69; GBRV HSE 1.84; Jang & Yu HSE hcp 2.09)
# EXX buffer per spin pool ~ full k grid x bands x EXX FFT grid x 16 B: k6 hcp 144 x 26 x 27*27*48 x 16 B = 2.1 GB per
# spin (x2 spins x2 pools); probe runs: 0.5/0.9 GB total (pw.x estimate, without the EXX buffer).
RES_DIAG = {"qk": "NTASKS=8\nMEM=8G\nHOURS=2\n", "k6": "NTASKS=16\nMEM=16G\nHOURS=4\n",
            "sm02": "NTASKS=8\nMEM=8G\nHOURS=2\n", "fsm": "NTASKS=8\nMEM=8G\nHOURS=3\n"}
POST_HSE_LOOP = """# fixed-spin-moment scan: the same HSE06-D3 SCF at the other moments (fsm<100 M>.in)
for f in fsm*.in; do
    o=${f%.in}.out
    grep -q "JOB DONE" "$o" 2>/dev/null && continue
    mpirun pw.x -nk 2 -in "$f" > "$o"
done
for f in fsm*.in; do grep -q "EXX self-consistency reached" "${f%.in}.out" && grep -q "JOB DONE" "${f%.in}.out" || exit 1; done
"""


def with_tot_mag(text, m):
    """Fixed total moment (muB per cell); pw.x then uses two Fermi energies."""
    return re.sub(r"(?m)^(\s*nspin = 2\n)", lambda g: g.group(1) + "  tot_magnetization = %.2f\n" % m, text, count=1)


def diag_inputs():
    """HSE probe diagnosis -> dft/runs/bench/Co_<fcc|hcp>/hse_d3_nc_<qk|k6|sm02|fsm>, list in dft/bench_r0_diag.txt."""
    runs = []

    def add(system, rung, text, start, **kw):
        path = os.path.join(BENCH, system, rung)
        write(path, text, {"system": system, "rung": rung, "start": start, "stage": "R0 stage 2 NC diagnosis"}, **kw)
        runs.append(path)

    for system, (k0, nq0) in NC_PROBE.items():
        src = stage1_dir(system, "pbe_d3")
        template = open(os.path.join(src, "relax.in")).read()
        atoms, labels = final(src), labels_of(template)
        nat = len(atoms)
        dense = tuple(int(x) for x in re.search(r"K_POINTS automatic\n\s*(\d+) (\d+) (\d+)", template).groups())

        def hse(k, nq):
            t = with_hse(with_nc(with_structure(template, atoms, labels, kpts=k), NC_PROBE_ECUT), nq)
            t = re.sub(r"(?m)^\s*tprnfor = .*\n", "", t)
            return re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = " + HSE_CONV, t)

        def mesh(k, nq):
            return "k %s, q %s" % ("x".join(map(str, k)), "x".join(map(str, nq)))

        where = "PBE-D3 structure of %s; SG15 %d Ry" % (os.path.relpath(src, ROOT), NC_PROBE_ECUT)
        k, nq = DIAG_MESH["qk"][system]
        add(system, "hse_d3_nc_qk", hse(k, nq), "%s; HSE %s (q = k); PBE reference: hse_d3_nc_probe" % (
            where, mesh(k, nq)), resources=RES_DIAG["qk"])
        k, nq = DIAG_MESH["k6"][system]
        files = {"pbe_khse.in": with_nc(with_structure(template, atoms, labels, kpts=k), NC_PROBE_ECUT),
                 "pbe_kdense.in": with_nc(with_structure(template, atoms, labels, kpts=dense), NC_PROBE_ECUT)}
        add(system, "hse_d3_nc_k6", hse(k, nq), "%s; HSE %s (q/k = 1/2)" % (where, mesh(k, nq)),
            resources=RES_DIAG["k6"], post=POST_KCORR, files=files)
        sm = re.sub(r"degauss = \S+", "degauss = 0.02", hse(k0, nq0))
        add(system, "hse_d3_nc_sm02", sm, "%s; HSE %s, degauss 0.02 Ry" % (where, mesh(k0, nq0)),
            resources=RES_DIAG["sm02"])
        fsm = {"fsm%03d.in" % round(100 * m): with_tot_mag(hse(k0, nq0), m * nat) for m in DIAG_FSM[1:]}
        add(system, "hse_d3_nc_fsm", with_tot_mag(hse(k0, nq0), DIAG_FSM[0] * nat),
            "%s; HSE %s; fixed moment %s muB/Co (relax.in: first, post.sh: rest)" % (
                where, mesh(k0, nq0), "/".join(map(str, DIAG_FSM))),
            resources=RES_DIAG["fsm"], post=POST_HSE_LOOP, files=fsm)
    rel = [os.path.relpath(r, os.path.dirname(ROOT)) for r in runs]
    open(os.path.join(os.path.dirname(ROOT), "bench_r0_diag.txt"), "w").write("\n".join(rel) + "\n")
    print("HSE probe diagnosis: %d run directories (dft/bench_r0_diag.txt)" % len(rel))


DEXX_OK = 1e-6       # Ry: accept an HSE run stopped by hand (pw.EXIT) once dexx is below this (QE 7.1 stops only at
EXX_STOPPED = {}     # dexx < conv_thr). 2026-12-03: Co_fcc 2-cycle (outer energies alternate by 5.3 meV, dexx 3e-8
                     # because fock2 alternates around fock1); Co atom seed d3 dexx noise 4-5e-10 > conv_thr 1e-10.
                     # Energy then = mean of the last two outer energies; EXX_STOPPED[path] = (dexx Ry, half spread eV)


def scf_energy(path, out, hybrid):
    """(E in eV, total magnetization, per-site moments) of a finished SCF, or None. hybrid: the "!!" energy after
    EXX self-consistency; if the run was stopped with dexx < DEXX_OK, the mean of the last two outer EXX energies
    (noted in EXX_STOPPED); else the last "!" energy."""
    from ase.units import Ry
    f = os.path.join(path, out)
    if not os.path.exists(f):
        return None
    t = open(f).read()
    if "JOB DONE" not in t:
        return None
    if hybrid and "EXX self-consistency reached" not in t:
        outer = re.findall(r"(?m)^\s+total energy\s+=\s+(-?[\d.]+) Ry\n\s+Harris-Foulkes estimate\s+=.*\n"
                           r"\s+est\. exchange err \(dexx\)\s+=\s+([-+\d.Ee]+) Ry", t)
        if len(outer) < 2 or float(outer[-1][1]) >= DEXX_OK:
            return None
        e2 = [float(x[0]) * Ry for x in outer[-2:]]
        EXX_STOPPED[os.path.join(path, out)] = (float(outer[-1][1]), abs(e2[1] - e2[0]) / 2)
        e = [str(sum(e2) / 2 / Ry)]
    else:
        e = re.findall(r"(?m)^%s\s+total energy\s+=\s+(-?[\d.]+) Ry" % ("!!" if hybrid else "!"), t)
    if not e:
        return None
    tot = re.findall(r"total magnetization\s*=\s*(-?[\d.]+)", t)
    site = t.rsplit("Magnetic moment per site", 1)[-1] if "Magnetic moment per site" in t else ""
    return float(e[-1]) * Ry, float(tot[-1]) if tot else 0.0, [
        float(m) for m in re.findall(r"magn=\s*(-?[\d.]+)", site.split("\n\n")[0])]


def stage2():
    """HSE06-D3//PBE-D3 against experiment, beside PBE-D3 at the same structures -> data/bench_stage2.csv.
    Solids k-corrected (see stage2_inputs); PBE-D3 solids from pbe_kdense.out, molecules from stage 1, the PBE atom
    from the U-ramp checks (stage2.out; D3 of one atom is zero). Atom: the lower of the two seeds; -TS is zero at
    Gaussian 0.0005 Ry (integer occupations in the ramp checks), so F = E. Experimental 0 K enthalpies minus ZPE:
    gas ZPE from experiment, solid ZPE from the PBE-D3 phonons (stage 1b)."""
    import pandas as pd
    from ase.units import invcm
    rows = []

    def add(quantity, system, rung, dft, exp, unit, note=""):
        rows.append(dict(quantity=quantity, system=system, rung=rung, dft=dft, exp=exp,
                         diff=None if dft is None or exp is None else dft - exp, unit=unit, note=note))

    e = {"pbe_d3": {}, "hse_d3": {}}
    mag = {"pbe_d3": {}, "hse_d3": {}}
    for system in HSE_MESH:
        path = os.path.join(BENCH, system, "hse_d3")
        h, pk, pd_ = (scf_energy(path, "relax.out", True), scf_energy(path, "pbe_khse.out", False),
                      scf_energy(path, "pbe_kdense.out", False))
        if pk and pd_:
            e["pbe_d3"][system], mag["pbe_d3"][system] = pd_[0], pd_[1:]
            add("k correction E(dense) - E(HSE mesh), PBE-D3", system, "pbe_d3", pd_[0] - pk[0], None, "eV/cell")
        if h and pk and pd_:
            e["hse_d3"][system], mag["hse_d3"][system] = h[0] + pd_[0] - pk[0], h[1:]
    for mol in GAS:
        h = scf_energy(os.path.join(BENCH, mol, "hse_d3"), "relax.out", True)
        if h:
            e["hse_d3"][mol] = h[0]
        p = stage1_run(mol, "pbe_d3")
        if p:
            e["pbe_d3"][mol] = p["atoms"].get_potential_energy()
    for rung, rel, out, hybrid in (("hse_d3", "hse_d3_ramp_%s", "hse.out", True),
                                   ("pbe_d3", os.path.join("..", "check", "Co_atom_ramp_%s"), "stage2.out", False)):
        seeds = {s: scf_energy(os.path.join(BENCH, "Co_atom", rel % s), out, hybrid) for s in RAMP_MINORITY}
        seeds = {s: v[0] for s, v in seeds.items() if v}
        if seeds:
            e[rung]["Co_atom"] = min(seeds.values())
        if len(seeds) == 2:
            add("Co atom E(seed d3) - E(seed d2)", "Co_atom", rung, seeds["d3"] - seeds["d2"], None, "eV")
    zpe = {"N2": exp_value("N2", "ZPE")[0] * invcm, "H2": exp_value("H2", "ZPE")[0] * invcm,
           "H2O": exp_value("H2O", "ZPE (best estimate)")[0] * KCAL,
           "NH3": exp_value("NH3", "ZPE (best estimate)")[0] * KCAL}                       # eV
    try:
        zs = {s: solid(s, "pbe_d3", [0.0])[1][0] for s in ("Co_hcp", "CoO")}             # eV per Co / per CoO
    except FileNotFoundError:
        zs = None
    hf0 = {s: exp_value(s + ("_g" if s != "CoO" else "_cr"), "ΔfH°", 0)[0] / EV for s in ("H2O", "NH3", "CoO")}
    for rung in ("pbe_d3", "hse_d3"):
        E, M = e[rung], mag[rung]
        if "Co_hcp" in M:
            add("moment per Co", "Co_hcp", rung, M["Co_hcp"][0] / 2, exp_value("Co_hcp", "magnetic moment per atom")[0],
                "muB", "DFT spin only; exp includes the orbital moment")
        if "Co_fcc" in M:
            add("moment per Co", "Co_fcc", rung, M["Co_fcc"][0], None, "muB")
        if "CoO" in M and M["CoO"][1]:
            add("|moment| per Co", "CoO", rung, float(np.mean(np.abs(M["CoO"][1][:2]))), None, "muB",
                "integrated in QE's atomic sphere")
        if "Co_hcp" in E and "Co_fcc" in E:
            add("E(fcc) - E(hcp)", "Co", rung, 1000 * (E["Co_fcc"] - E["Co_hcp"] / 2),
                1000 * exp_value("Co_cr", "hcp→fcc transition enthalpy")[0] / EV, "meV/Co",
                "exp: transition enthalpy at 700 K; sign is the test")
        if "Co_hcp" in E and "Co_atom" in E:
            ref = exp_value("Co_g", "ΔfH°", 0)[0] / EV
            add("cohesive energy", "Co", rung, E["Co_atom"] - E["Co_hcp"] / 2, ref + zs["Co_hcp"] if zs else ref,
                "eV/Co", "exp: DeltasubH(0 K) + ZPE(hcp, PBE-D3 phonons)" if zs else "exp: DeltasubH(0 K), no ZPE")
        if all(s in E for s in ("CoO", "Co_hcp", "H2", "H2O")):
            dzpe = zpe["H2"] - zpe["H2O"] + (zs["CoO"] - zs["Co_hcp"] if zs else 0)
            add("Co + H2O -> CoO + H2", "reaction", rung, E["CoO"] / 2 + E["H2"] - E["Co_hcp"] / 2 - E["H2O"],
                hf0["CoO"] - hf0["H2O"] - dzpe, "eV", "exp: DeltarH(0 K) minus ZPE (gas exp, solids PBE-D3%s)"
                % ("" if zs else ": missing, solids left in"))
        if all(m in E for m in ("N2", "H2", "NH3")):
            dzpe = 2 * zpe["NH3"] - zpe["N2"] - 3 * zpe["H2"]
            add("N2 + 3 H2 -> 2 NH3", "reaction", rung, 2 * E["NH3"] - E["N2"] - 3 * E["H2"], 2 * hf0["NH3"] - dzpe,
                "eV", "exp: DeltarH(0 K) minus ZPE difference (%.3f eV)" % dzpe)
    for f, (dexx, half) in EXX_STOPPED.items():          # HSE runs stopped by hand: energy uncertainty
        add("EXX stopped: half spread of last two outer energies", os.path.relpath(f, BENCH).split(os.sep)[0],
            "hse_d3", half, None, "eV/cell", "%s, last dexx %.1e Ry" % (os.path.relpath(f, BENCH), dexx))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "bench_stage2.csv"), index=False, float_format="%.5g")
    pd.set_option("display.width", 200)
    if len(df):
        piv = df.pivot_table(index=["system", "quantity", "unit"], columns="rung", values="dft", aggfunc="first")
        piv.insert(0, "exp", df.groupby(["system", "quantity", "unit"]).exp.first())
        print(piv.round(4).to_string())
    print("-> data/bench_stage2.csv (%d rows)" % len(df))


def nc_report():
    """SG15 cutoff test and HSE probe (nc_inputs) -> data/bench_nc.csv.
    Cutoff test: PBE-D3 SCF at the stage-1 PBE-D3 structures (solids at the HSE k mesh), per ecutwfc: energy per atom
    and the benchmark differences, each relative to the highest cutoff. Probe: E_HSE - E_PBE per Co for fcc and hcp at
    the same coarse mesh (consistent exchange: equal to << 0.1 eV), and fcc - hcp with the PBE-D3 k correction."""
    import pandas as pd
    rows = []

    def add(section, quantity, system, ecut, value, unit, note=""):
        rows.append(dict(section=section, quantity=quantity, system=system, ecutwfc=ecut, value=value, unit=unit,
                         note=note))

    def nat(path, inp="relax.in"):
        return int(re.search(r"nat = (\d+)", open(os.path.join(path, inp)).read()).group(1))

    E, n = {}, {}
    for system in list(HSE_MESH) + list(GAS):
        path = os.path.join(BENCH, system, "nc_ecut")
        n[system] = nat(path)
        for ec in NC_ECUTS:
            r = scf_energy(path, "relax.out" if ec == NC_ECUTS[0] else "e%03d.out" % ec, False)
            if r:
                E[system, ec] = r[0]
    top = NC_ECUTS[-1]
    diffs = {  # benchmark differences as functions of the energies at one cutoff (per formula unit)
        "E(fcc) - E(hcp), meV/Co": (lambda e: 1000 * (e["Co_fcc"] - e["Co_hcp"] / 2), "meV/Co"),
        "Co + H2O -> CoO + H2": (lambda e: e["CoO"] / 2 + e["H2"] - e["Co_hcp"] / 2 - e["H2O"], "eV"),
        "N2 + 3 H2 -> 2 NH3": (lambda e: 2 * e["NH3"] - e["N2"] - 3 * e["H2"], "eV"),
    }
    for system in n:
        for ec in NC_ECUTS:
            if (system, ec) in E and (system, top) in E:
                add("cutoff", "E - E(%d Ry) per atom" % top, system, ec,
                    1000 * (E[system, ec] - E[system, top]) / n[system], "meV/atom")
    for q, (f, unit) in diffs.items():
        for ec in NC_ECUTS:
            try:
                v = f({s: E[s, ec] for s in n})
            except KeyError:
                continue
            add("cutoff", q, "difference", ec, v, unit)
            add("cutoff", q + ", minus value at %d Ry" % top, "difference", ec,
                v - f({s: E[s, top] for s in n}) if all((s, top) in E for s in n) else None, unit)
    p = {}
    for system in NC_PROBE:
        path = os.path.join(BENCH, system, "hse_d3_nc_probe")
        h, pk, pd_ = (scf_energy(path, "relax.out", True), scf_energy(path, "pbe_khse.out", False),
                      scf_energy(path, "pbe_kdense.out", False))
        nco = nat(path)
        if not (h and pk):
            continue
        p[system] = dict(n=nco, h=h[0], pk=pk[0], pd=pd_[0] if pd_ else None)
        add("probe", "E_HSE - E_PBE per Co (probe k mesh)", system, NC_PROBE_ECUT, (h[0] - pk[0]) / nco, "eV/Co")
        add("probe", "moment per Co, HSE06-D3", system, NC_PROBE_ECUT, h[1] / nco, "muB")
        add("probe", "moment per Co, PBE-D3", system, NC_PROBE_ECUT, pk[1] / nco, "muB")
        if pd_:
            add("probe", "k correction E(dense) - E(probe mesh), PBE-D3", system, NC_PROBE_ECUT, pd_[0] - pk[0],
                "eV/cell")
        wall = re.findall(r"PWSCF\s+:.*CPU\s+(.*) WALL", open(os.path.join(path, "relax.out")).read())
        add("probe", "HSE run wall time", system, NC_PROBE_ECUT, None, "", wall[-1].strip() if wall else "")
    if len(p) == 2:
        f_, h_ = p["Co_fcc"], p["Co_hcp"]
        add("probe", "probe test: (E_HSE - E_PBE)_fcc - (E_HSE - E_PBE)_hcp", "Co", NC_PROBE_ECUT,
            1000 * ((f_["h"] - f_["pk"]) / f_["n"] - (h_["h"] - h_["pk"]) / h_["n"]), "meV/Co",
            "GBRV USPP: 0.77 eV apart; passes if << 100 meV")
        if f_["pd"] is not None and h_["pd"] is not None:
            for lab, key in (("HSE06-D3, k-corrected", "h"), ("PBE-D3, dense mesh", "pd")):
                ef = f_[key] + (f_["pd"] - f_["pk"] if key == "h" else 0)
                eh = h_[key] + (h_["pd"] - h_["pk"] if key == "h" else 0)
                add("probe", "E(fcc) - E(hcp), " + lab, "Co", NC_PROBE_ECUT, 1000 * (ef / f_["n"] - eh / h_["n"]),
                    "meV/Co", "exp +4.68 meV/Co (transition enthalpy at 700 K)")
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "bench_nc.csv"), index=False, float_format="%.6g")
    pd.set_option("display.width", 200)
    cut = df[df.section == "cutoff"].pivot_table(index=["system", "quantity", "unit"], columns="ecutwfc",
                                                 values="value", aggfunc="first")
    print(cut.round(4).to_string())
    print(df[df.section == "probe"].drop(columns="section").to_string(index=False))
    print("-> data/bench_nc.csv (%d rows)" % len(df))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "inputs"
    {"inputs": inputs, "phonons": phonons, "thermo": thermo, "stage1": stage1, "checks": checks,
     "checks_report": checks_report, "stage2_inputs": stage2_inputs, "stage2": stage2, "nc_inputs": nc_inputs,
     "nc_report": nc_report, "diag_inputs": diag_inputs}[cmd](*sys.argv[2:])
