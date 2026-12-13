"""Export SACred pw.x results to JSON for the viewer (site/viewer/public/data/).

    python site/viewer/export.py

Reads only local outputs (after dft/sync.sh pull) and the analysis tables in data/:
  index.json            site list (motif, metal, dG_H, E_f, states), S3 paths, S1 mode sets
  sites/<dir>.json      every state of a site (bare, H states, N loss, escape end, ...): relax frames, energy,
                        total and per-atom moments (scf.out if present, else the last relax frame)
  paths/<dir>.json      S3 escape path: site -> IDPP images (single points) -> endpoint, dE per image
  modes/<dir>.json      S1 partial-Hessian modes (Co + 4 donors displaced): frequencies and displacement vectors
  pdos/<dir>.json       projwfc.x PDOS per spin, E - E_F in PDOS_WIN: metal d, donor p (sum), H s; eps_d and m_d as
                        dft/dband_test.py. bare = pdos_scf_bare (3x3x1 SCF, E_F of relax.out); the two Co sites use
                        pdos_k4_bare / pdos_k4_H_M (nscf 4x4x1, E_F of nscf.out, as Fig. S1)
Positions are rounded to 1e-3 A, relax trajectories cut to at most MAX_FRAMES frames (first and last kept).
"""
import glob
import io
import json
import os
import re
import sys
import tarfile

import numpy as np
import pandas as pd
from ase import Atoms
from ase.io import read

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(PROJ, "dft"))
from bench import final                                           # noqa: E402
from make_inputs import ROOT, TIGHT_SITES, dirname                # noqa: E402
import s1_fd                                                      # noqa: E402
sys.path.insert(0, os.path.join(PROJ, "materials", "graphene"))
from check_sites import classify                                  # noqa: E402

OUT = os.path.join(HERE, "public", "data")
GRAPHENE = os.path.join(ROOT, "graphene")
DATA = os.path.join(PROJ, "data")
MAX_FRAMES = 40
PDOS_WIN, PDOS_STEP = (-8.0, 4.0), 2                               # eV window, keep every 2nd point (0.04 eV)
SKIP = re.compile(r"^(conv_|hse|fd_|spin_|esc_img|pdos_|_)")       # convergence tests, HSE, FD, spin scans, images, PDOS


def r3(x):
    return [round(float(v), 3) for v in np.ravel(x)]


def frames_of(path):
    """Relax frames of relax.out (ASE), without the +U occupation blocks bench.final cuts."""
    f = os.path.join(path, "relax.out")
    if not os.path.exists(f):
        return []
    text = re.sub(r" *=+ HUBBARD OCCUPATIONS =+\n.*?Number of occupied Hubbard levels.*?\n\n", "",
                  open(f).read(), flags=re.S)
    try:
        return read(io.StringIO(text), format="espresso-out", index=":")
    except Exception:
        return []


def state_json(path):
    """One state: symbols, cell, frames (flat positions), energies; final energy and moments."""
    fr = frames_of(path)
    end = None
    for out in ("scf.out", "relax.out"):
        if os.path.exists(os.path.join(path, out)):
            try:
                end = final(path, out)
                break
            except Exception:
                pass
    if end is None:
        return None
    if len(fr) > MAX_FRAMES:
        keep = np.unique(np.linspace(0, len(fr) - 1, MAX_FRAMES).round().astype(int))
        fr = [fr[k] for k in keep]
    fr = [a for a in fr if len(a) == len(end)]
    res = end.calc.results if end.calc else {}
    mm = res.get("magmoms")
    meta = os.path.join(path, "meta.json")
    stage = json.load(open(meta)).get("stage", "") if os.path.exists(meta) else ""
    return {"symbols": end.get_chemical_symbols(), "cell": r3(end.cell), "pos": r3(end.positions),
            "E": round(float(res["energy"]), 5) if "energy" in res else None,
            "mag_atoms": r3(mm) if mm is not None else None,
            "frames": [r3(a.positions) for a in fr],
            "frame_E": [round(float(a.calc.results.get("energy", np.nan)), 5) if a.calc else None for a in fr],
            "stage": stage}


def total_mag(path):
    for out in ("scf.out", "relax.out"):
        f = os.path.join(path, out)
        if os.path.exists(f):
            m = re.findall(r"total magnetization\s+=\s+(-?\d+\.\d+)", open(f).read())
            if m:
                return float(m[-1])
    return None


def site_note(st, imetal, idonors):
    """Bonding note for one state: check_sites.classify on the final geometry (None if the site is intact)."""
    a = Atoms(st["symbols"], positions=np.reshape(st["pos"], (-1, 3)), cell=np.reshape(st["cell"], (3, 3)), pbc=True)
    return classify(a, imetal, idonors)


def sites():
    dgh = pd.read_csv(os.path.join(DATA, "dgh_graphene.csv"))
    best = dgh.sort_values("dG_H", key=lambda s: s.abs()).drop_duplicates("motif").set_index("motif")
    index = []
    os.makedirs(os.path.join(OUT, "sites"), exist_ok=True)
    for d in sorted(os.listdir(GRAPHENE)):
        sdir = os.path.join(GRAPHENE, d)
        if d.startswith("_") or not os.path.isdir(sdir):
            continue
        states = {}
        for s in sorted(os.listdir(sdir)):
            p = os.path.join(sdir, s)
            if os.path.isdir(p) and not SKIP.match(s):
                j = state_json(p)
                if j:
                    j["mag"] = total_mag(p)
                    states[s] = j
        if not states:
            continue
        mf = os.path.join(sdir, "bare", "meta.json")
        notes = {}
        if os.path.exists(mf):
            m = json.load(open(mf))
            for k, j in states.items():
                n = site_note(j, m["imetal"], m["idonors"])
                if n:
                    j["note"] = n
                    notes[k] = n["kind"]
        motif = next((m for m in best.index if dirname(m) == d), d)
        row = best.loc[motif] if motif in best.index else None
        g = lambda k: (None if row is None or pd.isna(row[k]) else round(float(row[k]), 3))   # noqa: E731
        index.append({"dir": d, "motif": motif, "metal": motif.split("-")[0], "states": list(states),
                      "dG_H": g("dG_H"), "dG_state": None if row is None else row["state"], "E_f": g("E_f"),
                      "mag_bare": g("mag_bare"), "stability": motif in TIGHT_SITES,
                      "note": notes.get("bare"), "note_dG": notes.get(None if row is None else row["state"])})
        json.dump({"dir": d, "motif": motif, "states": states}, open(os.path.join(OUT, "sites", d + ".json"), "w"),
                  separators=(",", ":"))
    return index


def paths():
    """S3 escape paths from data/stability_s3_img.csv (energies) and the image outputs (geometries)."""
    img = pd.read_csv(os.path.join(DATA, "stability_s3_img.csv"))
    out = []
    os.makedirs(os.path.join(OUT, "paths"), exist_ok=True)
    for motif, g in img.groupby("system", sort=False):
        d = dirname(motif)
        frames, sym, cell = [], None, None
        for _, r in g.sort_values("image").iterrows():
            run_dir, fname = os.path.split(os.path.join(GRAPHENE, d, r["run"]))
            if not os.path.exists(os.path.join(run_dir, fname)):
                run_dir, fname = run_dir, "relax.in"          # unconverged image: geometry from the input
            try:
                a = final(run_dir, fname) if fname.endswith(".out") else read(os.path.join(run_dir, fname),
                                                                               format="espresso-in")
            except Exception:
                a = read(os.path.join(run_dir, "relax.in"), format="espresso-in")
            sym, cell = a.get_chemical_symbols(), r3(a.cell)
            frames.append({"image": int(r["image"]), "s": round(float(r["s"]), 4), "pos": r3(a.positions),
                           "dE": None if pd.isna(r["dE_eV"]) else round(float(r["dE_eV"]), 3),
                           "mag": None if pd.isna(r["mag_muB"]) else float(r["mag_muB"]),
                           "converged": bool(r["converged"]), "run": r["run"]})
        json.dump({"motif": motif, "symbols": sym, "cell": cell, "frames": frames},
                  open(os.path.join(OUT, "paths", d + ".json"), "w"), separators=(",", ":"))
        out.append({"dir": d, "motif": motif, "n": len(frames)})
    return out


def modes():
    """S1 partial-Hessian normal modes with displacement vectors (as s1_fd.partial_modes, plus eigenvectors)."""
    from ase import units
    out = []
    os.makedirs(os.path.join(OUT, "modes"), exist_ok=True)
    ref = pd.read_csv(os.path.join(DATA, "stability_s1_modes.csv"))
    for name, base, s0, atoms, idx in s1_fd.structures():
        forces = {}
        for path in sorted(glob.glob(base + "_[0-9]*")):
            forces.update(s1_fd.disp_forces(path)[0])
        need = [(i, a, s) for i in idx for a in range(3) for s in (1, -1)]
        if any(k not in forces for k in need):
            print("modes: %s incomplete, skipped" % name)
            continue
        n = len(idx)
        cols = np.ravel([[3 * j + b for b in range(3)] for j in idx])
        H = np.zeros((3 * n, 3 * n))
        for k, i in enumerate(idx):
            for a in range(3):
                H[3 * k + a] = -(forces[(i, a, 1)] - forces[(i, a, -1)]).ravel()[cols] / (2 * s1_fd.DELTA)
        H = (H + H.T) / 2
        m = np.repeat(atoms.get_masses()[idx], 3)
        w2, v = np.linalg.eigh(H / np.sqrt(np.outer(m, m)))
        s = units._hbar * 1e10 / np.sqrt(units._e * units._amu)
        e = s * np.sign(w2) * np.sqrt(np.abs(w2))
        order = np.argsort(e)
        e, v = e[order], v[:, order]
        disp = v / np.sqrt(m)[:, None]                                  # Cartesian displacement pattern
        disp /= np.abs(disp).max(axis=0)
        nu = e * s1_fd.CM1
        r = ref[ref.system == name].nu_cm1.to_numpy()
        assert len(r) == len(nu) and np.abs(np.sort(r) - nu).max() < 0.1, "modes differ from stability_s1_modes.csv"
        d = dirname(name) if name in TIGHT_SITES else name
        json.dump({"system": name, "symbols": atoms.get_chemical_symbols(), "cell": r3(atoms.cell),
                   "pos": r3(atoms.positions), "idx": [int(i) for i in idx],
                   "modes": [{"nu_cm1": round(float(x), 1), "vec": r3(disp[:, k])} for k, x in enumerate(nu)]},
                  open(os.path.join(OUT, "modes", d + ".json"), "w"), separators=(",", ":"))
        out.append({"dir": d, "system": name, "n": len(nu), "n_imag": int((nu < 0).sum())})
    return out


def pdos_state(d, tgz, efile):
    """Metal d, donor p and H s PDOS (up, down) of one projwfc.x run; eps_d (-10..5 eV) and m_d (-15..0 eV)."""
    meta = json.load(open(os.path.join(d, "meta.json")))
    metal = meta["motif"].split("-")[0]
    ef = float(re.findall(r"the Fermi energy is\s+(-?[\d.]+)", open(os.path.join(d, efile)).read())[-1])
    t = tarfile.open(os.path.join(d, tgz))
    names = t.getnames()

    def summed(atoms, shell):
        up = dn = e = None
        for i in atoms:
            for n in names:
                if re.search(r"atm#%d\([A-Za-z]+\)_wfc#\d+\(%s\)$" % (i + 1, shell), n):
                    raw = t.extractfile(n).read().decode()
                    a = np.loadtxt(io.StringIO(raw), comments="#")
                    u, w = (a[:, 1], a[:, 2]) if "ldosup" in raw.split("\n")[0] else (a[:, 1] / 2, a[:, 1] / 2)
                    e = a[:, 0] - ef
                    up, dn = (u, w) if up is None else (up + u, dn + w)
        return e, up, dn

    e, mu, md = summed([meta["imetal"]], "d")
    _, pu, pd_ = summed(meta["idonors"], "p")
    w, o = (e > -10) & (e < 5), (e > -15) & (e < 0)
    tot = mu + md
    eps = np.trapezoid(e[w] * tot[w], e[w]) / np.trapezoid(tot[w], e[w])
    m_d = abs(np.trapezoid(mu[o], e[o]) - np.trapezoid(md[o], e[o]))
    k = np.where((e >= PDOS_WIN[0]) & (e <= PDOS_WIN[1]))[0][::PDOS_STEP]
    r = lambda y: [round(float(v), 3) for v in y[k]]                               # noqa: E731
    out = {"src": os.path.relpath(os.path.join(d, tgz), PROJ), "E_F": ef, "E": [round(float(v), 3) for v in e[k]],
           "d_up": r(mu), "d_dn": r(md), "p_up": r(pu), "p_dn": r(pd_), "eps_d": round(float(eps), 3),
           "m_d": round(float(m_d), 2), "metal": metal,
           "donors": sorted({re.sub(r"\d", "", n.split("(")[1].split(")")[0]) for n in names
                             for i in meta["idonors"] if "atm#%d(" % (i + 1) in n})}
    if meta.get("ih") is not None:
        _, hu, hd = summed([meta["ih"]], "s")
        if hu is not None:
            out["h_up"], out["h_dn"] = r(hu), r(hd)
    return out


def pdos(index):
    """data/pdos/<dir>.json for every site with a projwfc.x run; sets index rows' "pdos" to the state list."""
    os.makedirs(os.path.join(OUT, "pdos"), exist_ok=True)
    n = 0
    for row in index:
        sd = os.path.join(GRAPHENE, row["dir"])
        cand = [("bare", "pdos_k4_bare", "pdos.tgz", "nscf.out"), ("bare", "pdos_scf_bare", "pdos_scf.tgz", "relax.out"),
                ("H_M", "pdos_k4_H_M", "pdos.tgz", "nscf.out")]
        states = {}
        for st, sub, tgz, ef in cand:
            d = os.path.join(sd, sub)
            if st not in states and os.path.exists(os.path.join(d, tgz)) and os.path.exists(os.path.join(d, ef)):
                try:
                    states[st] = pdos_state(d, tgz, ef)
                except Exception as e:                                         # noqa: BLE001
                    print("pdos: %s/%s skipped (%s)" % (row["dir"], sub, e))
        if states:
            json.dump({"dir": row["dir"], "motif": row["motif"], "states": states},
                      open(os.path.join(OUT, "pdos", row["dir"] + ".json"), "w"), separators=(",", ":"))
            row["pdos"] = list(states)
            n += 1
    print("pdos: %d sites" % n)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    idx = {"sites": sites(), "paths": paths(), "modes": modes(),
           "source": "SACred pw.x outputs (PBE-D3); dG_H from data/dgh_graphene.csv, S3 from "
                     "data/stability_s3_img.csv, S1 modes as data/stability_s1_modes.csv"}
    pdos(idx["sites"])
    json.dump(idx, open(os.path.join(OUT, "index.json"), "w"), indent=1)
    size = sum(os.path.getsize(f) for f in glob.glob(os.path.join(OUT, "**", "*.json"), recursive=True))
    print("%d sites, %d paths, %d mode sets, %.1f MB in %s" % (len(idx["sites"]), len(idx["paths"]),
                                                               len(idx["modes"]), size / 1e6, OUT))
