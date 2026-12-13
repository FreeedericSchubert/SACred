"""Steps of one run directory on Curta (pure Python 3.6, no packages): relax -> restart -> SCF.

    python3 step.py relaxed    # exit 0 if relax.out finished with final coordinates
    python3 step.py restart    # unfinished relax.out: move it aside, put its last geometry into relax.in
    python3 step.py scf        # write scf.in (3x3x1 k) from relax.in and the final geometry
    python3 step.py pwdone     # exit 0 if scf.out converged and finished (gamma_only runs: if relaxed)
    python3 step.py done       # pwdone, and post.done if the directory has a post.sh (e.g. hp.x after pw.x)

A file scf_conv_thr in the run directory (e.g. 1.0d-5) replaces conv_thr in scf.in: for an SCF that oscillates below
its threshold without reaching it (dft/make_inputs.py scf_retry). A file scf_tot_mag (e.g. 3.73) adds
tot_magnetization to scf.in: a fixed-moment SCF for a moment that wanders; the run's post.sh then runs the free SCF
from that density into scf.out (dft/make_inputs.py scf_fixmag). An earlier scf.out is kept as scf.out.<k>.
"""
import os
import re
import sys

KPTS_SCF = "3 3 1 0 0 0"


def read(path):
    with open(path) as f:
        return f.read()


def finished(out, inp):
    """pw.x output finished and its last SCF cycle converged. With scf_must_converge = .false. pw.x prints
    "convergence has been achieved" also at electron_maxstep (12-12 audit), so N must be < maxstep (default 100)."""
    m = re.search(r"electron_maxstep\s*=\s*(\d+)", inp)
    n = re.findall(r"convergence has been achieved in\s+(\d+) iterations", out)
    return "JOB DONE" in out and bool(n) and int(n[-1]) < (int(m.group(1)) if m else 100)


def nat(text):
    return int(re.search(r"nat\s*=\s*(\d+)", text).group(1))


def last_positions(out, n):
    """Last ATOMIC_POSITIONS block of a pw.x output (list of 'El x y z' lines) or None."""
    i = out.rfind("ATOMIC_POSITIONS")
    if i < 0:
        return None
    lines = out[i:].splitlines()[1:n + 1]
    return [" ".join(l.split()[:4]) for l in lines]


def replace_positions(inp, pos):
    """New positions into an input, keeping the if_pos flags of the old lines."""
    head, tail = inp.split("ATOMIC_POSITIONS angstrom\n")
    old = tail.splitlines()
    n = len(pos)
    new = []
    for p, o in zip(pos, old[:n]):
        flags = o.split()[4:]
        new.append("  " + p + ("  " + " ".join(flags) if flags else ""))
    return head + "ATOMIC_POSITIONS angstrom\n" + "\n".join(new) + "\n" + "\n".join(old[n:]) + "\n"


def relaxed():
    return os.path.exists("relax.out") and "End final coordinates" in read("relax.out")


def main(cmd):
    if cmd == "relaxed":
        return 0 if relaxed() else 1
    if cmd == "restart":
        if not os.path.exists("relax.out"):
            return 0
        k = 1
        while os.path.exists("relax.out.%d" % k):
            k += 1
        out = read("relax.out")
        os.rename("relax.out", "relax.out.%d" % k)
        inp = read("relax.in")
        pos = last_positions(out, nat(inp))
        if pos:
            with open("relax.in", "w") as f:
                f.write(replace_positions(inp, pos))
            print("restart from the last geometry of relax.out.%d" % k)
        return 0
    if cmd == "scf":
        if not relaxed():
            return 1
        out = read("relax.out")
        final = out[out.rfind("Begin final coordinates"):]
        inp = read("relax.in")
        scf = replace_positions(inp, last_positions(final, nat(inp)))
        scf = scf.replace("calculation = 'relax'", "calculation = 'scf'")
        scf = scf.replace("K_POINTS gamma", "K_POINTS automatic\n  " + KPTS_SCF)
        if os.path.exists("scf_conv_thr"):
            scf = re.sub(r"(?m)^(\s*)conv_thr = \S+", r"\g<1>conv_thr = " + read("scf_conv_thr").strip(), scf)
        if os.path.exists("scf_tot_mag"):
            scf = scf.replace("nspin = 2\n", "nspin = 2\n  tot_magnetization = %s\n" % read("scf_tot_mag").strip())
        if os.path.exists("scf.out"):
            k = 1
            while os.path.exists("scf.out.%d" % k):
                k += 1
            os.rename("scf.out", "scf.out.%d" % k)
        with open("scf.in", "w") as f:
            f.write(scf)
        return 0
    if cmd == "done":
        return main("pwdone") or (1 if os.path.exists("post.sh") and not os.path.exists("post.done") else 0)
    if cmd == "pwdone":
        if os.path.exists("gamma_only"):
            single = "calculation = 'scf'" in read("relax.in") and os.path.exists("relax.out") \
                and finished(read("relax.out"), read("relax.in"))
            return 0 if relaxed() or single else 1     # a Gamma single point (NEB images) is done when it converged
        ok = os.path.exists("scf.out") and os.path.exists("scf.in") and finished(read("scf.out"), read("scf.in"))
        return 0 if ok else 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else ""))
