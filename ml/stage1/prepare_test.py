"""Collect the DFT states of the two Co test sites for the stage-1 MACE test (run locally).

    python ml/stage1/prepare_test.py        # -> ml/stage1/dft_states.extxyz

Final frame of each Gamma-point relaxation (relax.out), the same kind of frame as the MACE v2 training data
(graphene_relax_gbrv.extxyz): bare site, H on Co (H_M), H on each donor (Hdonor_*), H on Co with the C donor
hydrogenated (CH_HM), and the H2 reference. E_dft and forces_dft are the DFT values of that frame.
"""
import glob
import json
import os

from ase.io import read, write

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "..", "..", "dft", "runs", "graphene")
SITES = {"Co-N3C:DV": "Co-N3C_DV", "Co-N2OC:DV:NONC": "Co-N2OC_DV_NONC"}


def frame(run, motif, state):
    out = os.path.join(run, "relax.out")
    if not os.path.exists(out) or "End final coordinates" not in open(out).read():
        print("skip (no finished relaxation):", run)
        return None
    a = read(out, format="espresso-out", index=-1)
    e, f = a.get_potential_energy(), a.get_forces()
    a.calc = None
    meta = json.load(open(os.path.join(run, "meta.json"))) if os.path.exists(os.path.join(run, "meta.json")) else {}
    # index lists as strings: extxyz keeps them unambiguous
    a.info.update(motif=motif, state=state, E_dft=e,
                  imetal=meta.get("imetal", -1),
                  idonors=" ".join(map(str, meta.get("idonors", []))),
                  fixed=" ".join(map(str, meta.get("fixed", []))))
    a.arrays["forces_dft"] = f
    return a


def main():
    frames = []
    for motif, site in SITES.items():
        states = ["bare", "H_M", "CH_HM"] + sorted(os.path.basename(p)
                                                   for p in glob.glob(os.path.join(RUNS, site, "Hdonor_*")))
        for s in states:
            a = frame(os.path.join(RUNS, site, s), motif, s)
            if a is not None:
                frames.append(a)
    h2 = frame(os.path.join(RUNS, "_ref", "H2"), "H2", "H2")
    if h2 is not None:
        frames.append(h2)
    out = os.path.join(HERE, "dft_states.extxyz")
    write(out, frames, format="extxyz")
    for a in frames:
        print("%-16s %-10s %3d atoms  E = %.4f eV" % (a.info["motif"], a.info["state"], len(a), a.info["E_dft"]))
    print("->", out)


if __name__ == "__main__":
    main()
