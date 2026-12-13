"""Why does the SG15 HSE06-D3 probe give fcc - hcp = -249 meV/Co? (2026-12-04)

Parses the EXX outer loop of the HSE06-D3 runs of bulk Co (dft/runs/bench/Co_{fcc,hcp}/<rung>/*.out) and splits
E_HSE - E_PBE per Co into
  it1   : first EXX iteration (ACE built from PBE orbitals; density relaxed at fixed ACE)
  relax : remaining self-consistent EXX relaxation (final - it1)
The reference E_PBE is the PBE-D3 SCF inside the same run (same k mesh). Inside an HSE run QE uses the HSE06 D3(BJ)
parameters, so this PBE step sits ~0.106 eV/Co below pbe_khse.out in both phases; it cancels in fcc - hcp.
Rungs:
  hse_d3_nc_probe : SG15 80 Ry, k fcc 4x4x4 / hcp 4x4x2, q 2x2x2, degauss 0.01 Ry, free moment (the failing probe)
  hse_d3          : GBRV stage 2 (Fock part invalid; kept for the relaxation part)
  hse_d3_nc_qk    : probe with q = k
  hse_d3_nc_sm02  : probe with degauss 0.02 Ry
  hse_d3_nc_k6    : fcc 6x6x6/q 3x3x3, hcp 6x6x4/q 3x3x2 (read once the run has finished)
  hse_d3_nc_fsm   : probe at fixed total moment 1.5/1.7/1.9/2.1 muB/Co (relax.out, fsm170/190/210.out). The PBE step
                    there is at the fixed moment too, so these energies are referenced to the probe's free-moment
                    PBE step (same structure, k, q, cutoff, smearing): E(M) - E_PBE(probe).
fcc - hcp of the final shift plus PBE-D3 fcc - hcp (SG15 80 Ry, data/bench_nc.csv) estimates the HSE06-D3 fcc - hcp.
Output: data/hse_probe_diag.csv (per-iteration history and summary rows).
"""
import csv
import re
from pathlib import Path

RY = 13.605693123  # eV
ROOT = Path(__file__).resolve().parent
RUNS = ROOT / "runs" / "bench"
OUT = ROOT.parent / "data" / "hse_probe_diag.csv"
NC = ROOT.parent / "data" / "bench_nc.csv"
NAT = {"Co_fcc": 1, "Co_hcp": 2}
RUNGS = ["hse_d3_nc_probe", "hse_d3", "hse_d3_nc_qk", "hse_d3_nc_sm02", "hse_d3_nc_k6"]
FSM = [("relax", 1.5), ("fsm170", 1.7), ("fsm190", 1.9), ("fsm210", 2.1)]  # file, fixed moment (muB/Co)


def history(path):
    """Return one dict per SCF block: block 0 is the PBE start, then one per EXX outer iteration."""
    t = path.read_text()
    # each inner SCF ends with "!" (final total energy) followed by -TS and magnetization; the EXX summary follows
    blocks = re.split(r"\n!+", t)[1:]  # "!!" marks the final EXX energy
    rows = []
    for b in blocks:
        e = float(re.match(r"\s+total energy\s+=\s+(-?\d+\.\d+)", b).group(1))
        ts = re.search(r"smearing contrib\. \(-TS\)\s+=\s+(-?\d+\.\d+)", b)
        mt = re.search(r"total magnetization\s+=\s+(-?\d+\.\d+)", b)
        ma = re.search(r"absolute magnetization\s+=\s+(-?\d+\.\d+)", b)
        dx = re.search(r"est\. exchange err \(dexx\)\s+=\s+(-?[\d.E+-]+)", b)
        fk = re.findall(r"\+ Fock energy \(ACE\)\s+=\s+(-?\d+\.\d+)", b)
        rows.append(dict(E_Ry=e, mTS_Ry=float(ts.group(1)) if ts else None, m_tot=float(mt.group(1)) if mt else None,
                         m_abs=float(ma.group(1)) if ma else None, dexx_Ry=float(dx.group(1)) if dx else None,
                         fock_Ry=float(fk[-1]) if fk else None))
    return rows


def read_run(path):
    """History of a finished run, or None; flags whether the EXX loop converged."""
    if not path.exists() or "JOB DONE" not in (t := path.read_text()):
        return None
    return history(path), "EXX self-consistency reached" in t


def split(h, n):
    """it1, final, relaxation and largest single EXX step (eV/Co) relative to the PBE step of the same run."""
    e0 = h[0]["E_Ry"]
    it1 = (h[1]["E_Ry"] - e0) * RY / n
    fin = (h[-1]["E_Ry"] - e0) * RY / n
    steps = [(h[i]["E_Ry"] - h[i - 1]["E_Ry"]) * RY / n for i in range(2, len(h))]
    jump = min(steps) if steps else None
    return dict(it1=it1, fin=fin, relax=fin - it1, jump=jump, jump_iter=2 + steps.index(jump) if steps else None,
                osc=abs(h[-1]["E_Ry"] - h[-2]["E_Ry"]) * RY / n)


def hist_rows(rung, s, n, h, conv, ref=None, m_fix=None):
    e0 = h[0]["E_Ry"] if ref is None else ref
    for i, r in enumerate(h):
        yield dict(kind="history", rung=rung, system=s, M_fixed=m_fix, exx_iter=i, exx_converged=conv, E_Ry=r["E_Ry"],
                   dE_vs_PBE_eV_per_Co=(r["E_Ry"] - e0) * RY / n, dexx_Ry=r["dexx_Ry"],
                   m_tot_per_Co=None if r["m_tot"] is None else r["m_tot"] / n,
                   m_abs_per_Co=None if r["m_abs"] is None else r["m_abs"] / n, mTS_Ry=r["mTS_Ry"],
                   fock_eV_per_Co=None if r["fock_Ry"] is None else r["fock_Ry"] * RY / n)


def pbe_fcc_hcp():
    """PBE-D3 E(fcc) - E(hcp) at SG15 80 Ry (meV/Co) from the cutoff test."""
    for r in csv.DictReader(NC.open()):
        if r["quantity"] == "E(fcc) - E(hcp), meV/Co" and r["ecutwfc"] == "80":
            return float(r["value"])


def main():
    out, summ, fsm, e0probe = [], {}, {}, {}
    for rung in RUNGS:
        for s, n in NAT.items():
            run = read_run(RUNS / s / rung / "relax.out")
            if run is None:
                continue
            h, conv = run
            out += hist_rows(rung, s, n, h, conv)
            summ[(rung, s)] = dict(split(h, n), conv=conv, m=h[-2]["m_tot"] / n)
            if rung == "hse_d3_nc_probe":
                e0probe[s] = h[0]["E_Ry"]
    for s, n in NAT.items():
        for f, m in FSM:
            run = read_run(RUNS / s / "hse_d3_nc_fsm" / f"{f}.out")
            if run is None or s not in e0probe:
                continue
            h, conv = run
            out += hist_rows("hse_d3_nc_fsm", s, n, h, conv, ref=e0probe[s], m_fix=m)
            fsm[(s, m)] = dict(E=(h[-1]["E_Ry"] - e0probe[s]) * RY / n, pbe=(h[0]["E_Ry"] - e0probe[s]) * RY / n,
                               shift=split(h, n)["fin"], conv=conv)
    for rung in RUNGS:
        for s in NAT:
            if (rung, s) not in summ:
                continue
            d = summ[(rung, s)]
            cv = "EXX converged" if d["conv"] else f"EXX NOT converged; last two iterations {1000 * d['osc']:.1f} meV/Co apart"
            for q, v, note in [("shift at EXX iteration 1", d["it1"], "E_HSE(it1) - E_PBE(same run)"),
                               ("shift final", d["fin"], f"E_HSE(final) - E_PBE(same run); {cv}"),
                               ("SCF relaxation after iteration 1", d["relax"], "final - it1"),
                               ("largest single EXX step", d["jump"], f"at EXX iteration {d['jump_iter']}"),
                               ("final total moment", d["m"], "muB/Co")]:
                out.append(dict(kind="summary", rung=rung, system=s, quantity=q, value=v,
                                unit="muB/Co" if q == "final total moment" else "eV/Co", note=note))
        if (rung, "Co_fcc") in summ and (rung, "Co_hcp") in summ:
            a, b = summ[(rung, "Co_fcc")], summ[(rung, "Co_hcp")]
            for q, k in [("fcc - hcp of shift at iteration 1", "it1"), ("fcc - hcp of SCF relaxation", "relax"),
                         ("fcc - hcp of final shift", "fin")]:
                out.append(dict(kind="summary", rung=rung, system="Co", quantity=q, value=(a[k] - b[k]) * 1000,
                                unit="meV/Co", note="probe criterion: final should be << 100 meV/Co"))
            pbe = pbe_fcc_hcp()
            out.append(dict(kind="summary", rung=rung, system="Co", quantity="HSE06-D3 fcc - hcp estimate",
                            value=pbe + (a["fin"] - b["fin"]) * 1000, unit="meV/Co",
                            note=f"PBE-D3 SG15 80 Ry {pbe:.1f} (bench_nc.csv) + fcc - hcp of final shift; "
                                 "hcp is the observed ground state, so the sign should be +" + ("" if a["conv"] and b["conv"] else
                                                                     "; one phase EXX NOT converged")))
    # fixed-moment scan: E(M) on the probe's PBE scale, the free-moment probe for comparison
    for s in NAT:
        pts = sorted((m, d) for (ss, m), d in fsm.items() if ss == s)
        for m, d in pts:
            out.append(dict(kind="summary", rung="hse_d3_nc_fsm", system=s, M_fixed=m,
                            quantity="E_HSE(M) - E_PBE(probe, free M)", value=d["E"], unit="eV/Co",
                            note=f"PBE(M) - PBE(free) {1000 * d['pbe']:.1f} meV/Co; "
                                 + ("EXX converged" if d["conv"] else "EXX NOT converged")))
        if pts and ("hse_d3_nc_probe", s) in summ:
            # same state => the free run lies on the E(M) curve, only slightly below the nearest scan point
            p = summ[("hse_d3_nc_probe", s)]
            mn, dn = min(pts, key=lambda x: abs(x[0] - p["m"]))
            out.append(dict(kind="summary", rung="hse_d3_nc_fsm", system=s, M_fixed=round(p["m"], 3),
                            quantity="free probe minus nearest fixed-moment point", value=(p["fin"] - dn["E"]) * 1000,
                            unit="meV/Co", note=f"nearest scan point M = {mn} muB/Co; tens of meV below it means the "
                                                "free run reached a state the fixed-moment run did not"))
    lows = {s: min(d["E"] for (ss, _), d in fsm.items() if ss == s) for s in NAT if any(k[0] == s for k in fsm)}
    if len(lows) == 2:
        pbe = pbe_fcc_hcp()
        v = (lows["Co_fcc"] - lows["Co_hcp"]) * 1000
        out.append(dict(kind="summary", rung="hse_d3_nc_fsm", system="Co", quantity="fcc - hcp of lowest scan points",
                        value=v, unit="meV/Co", note=f"shift difference; + PBE-D3 {pbe:.1f} gives {v + pbe:.0f} meV/Co"))
    keys = ["kind", "rung", "system", "M_fixed", "exx_iter", "exx_converged", "E_Ry", "dE_vs_PBE_eV_per_Co",
            "dexx_Ry", "m_tot_per_Co", "m_abs_per_Co", "mTS_Ry", "fock_eV_per_Co", "quantity", "value", "unit", "note"]
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in out:
            w.writerow({k: r.get(k) for k in keys})
    for r in out:
        if r["kind"] == "summary":
            m = "" if r.get("M_fixed") is None else f"M={r['M_fixed']}"
            print(f"{r['rung']:16s} {r['system']:7s} {m:8s} {r['quantity']:42s} {r['value']:10.4f} {r['unit']:7s} "
                  f"{r['note']}")


if __name__ == "__main__":
    main()
