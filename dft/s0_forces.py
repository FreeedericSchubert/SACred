# Usage (from dft/runs/graphene): python ../../s0_forces.py <run dirs>
# Max force on free atoms (if_pos 0 0 0 excluded) and last energies of the S0 graphene runs.
import re, sys, numpy as np
from ase.io import read
RY = 13.605693122994
for d in sys.argv[1:]:
    inp = open(d + "/relax.in").read().split("ATOMIC_POSITIONS", 1)[1].splitlines()[1:]
    fixed = []
    for l in inp:
        p = l.split()
        if len(p) < 4 or not re.match(r"^[A-Z][a-z]?\d*$", p[0]): break
        fixed.append(len(p) >= 7 and p[4:7] == ["0", "0", "0"])
    out = open(d + "/relax.out").read()
    at = read(d + "/relax.out", format="espresso-out", index=-1)
    f = np.linalg.norm(at.get_forces(), axis=1)[~np.array(fixed)]
    E = [float(x) for x in re.findall(r"(?m)^!\s+total energy\s+=\s+(-?[\d.]+)", out)]
    st = "converged" if "End of BFGS" in out else ("max_seconds" if "Maximum CPU time" in out else "?")
    print(f"{d}: {st}, steps {len(E)}, fixed {sum(fixed)}, fmax {f.max()/ (RY/0.529177):.2e} Ry/bohr, "
          f"last dE {1000*RY*(E[-1]-E[-2]) if len(E)>1 else float('nan'):.3f} meV, E {E[-1]:.8f} Ry")
