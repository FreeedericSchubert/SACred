"""Co d-band centre (E_F of nscf.out, window -10..5 eV) and d filling/moment (-15..0 eV) from pdos_k4_* (12-11).
    python dft/pdos_dband.py runs/graphene/Co-*/pdos_k4_* > ../data/pdos_dband.txt"""
import sys, tarfile, re, io, numpy as np
for d in sys.argv[1:]:
    for tag in ("pdos.tgz", "pdos_scf.tgz"):
        t = tarfile.open(f"{d}/{tag}")
        m = [n for n in t.getnames() if re.search(r"\(Co\)_wfc#\d+\(d\)$", n)][0]
        a = np.loadtxt(io.TextIOWrapper(t.extractfile(m)), comments="#")
        ef = float(re.findall(r"the Fermi energy is\s+(-?[\d.]+)", open(f"{d}/nscf.out").read())[-1])
        e = a[:, 0] - ef; up, dn = a[:, 1], a[:, 2]; tot = up + dn
        w = (e > -10) & (e < 5)
        c = np.trapezoid(e[w] * tot[w], e[w]) / np.trapezoid(tot[w], e[w])
        occ = lambda y: np.trapezoid(y[(e < 0) & (e > -15)], e[(e < 0) & (e > -15)])
        print(f"{d.split('graphene/')[1]:32s} {tag:13s} eps_d {c:6.2f} eV  n_d up {occ(up):.2f} dn {occ(dn):.2f} m_d {occ(up)-occ(dn):+.2f}")
