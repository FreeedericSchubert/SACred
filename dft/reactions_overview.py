"""All ab initio reactions of the stability work in one table (for the R0 dashboard), 2026-12-02;
updated 2026-12-04 (stage 1b, JANAF μ_Co, Fermi–Dirac ΔF_el, first HSE06-D3 try); 2026-12-05 (SG15 HSE06 probe
and diagnosis, decision PBE-D3 + JANAF for bulk Co, S0 E_f, S1 empty-site ZPE, S2 stage A, stage B1 running); 2026-12-05 evening (S1 ΔG_f(T) of Co-N2OC, Co-site ZPE,
stage B1 energies; ΔG_f quantity names carry T; B1 lowest-ΔG row); 2026-12-06 (S1 ΔG_f of Co-N3C from the
fixed-moment rerun fd_bare_3); 2026-12-08 (S3 DFT escape endpoint, after the xTB row so id+system bindings keep it).

Values are read from the result files; planned reactions carry no value. Run after bench.py stage1/checks_report/thermo/stage2,
mu_co.py, el_fd.py, analyse.py, hse_probe_diag.py, s1_fd.py analyse, s2_nloss.py analyse and stageb_analyse, s3_escape.py analyse.   python dft/reactions_overview.py   -> data/reactions_overview.csv
Columns: key (id.n), id, block, reaction, quantity, system, method, value, ref, ref_label, unit, status, next_step, source.
"""
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = lambda f: os.path.join(ROOT, "data", f)  # noqa: E731
SITES = ["Co-N3C:DV", "Co-N2OC:DV:NONC"]
RUNG = {"pbe_d3": "PBE-D3", "pbe": "PBE", "u1_d3": "PBE+U1-D3", "u2_d3": "PBE+U2-D3", "u3_d3": "PBE+U3-D3",
        "u4_d3": "PBE+U4-D3", "u5_d3": "PBE+U5-D3", "hp": "hp.x"}

b = pd.read_csv(D("bench_stage1.csv"))
c = pd.read_csv(D("bench_checks.csv"))
st = pd.read_csv(D("stability_graphene.csv")).set_index("motif")
xt = pd.read_csv(D("xtb_stability.csv")).drop_duplicates("motif").set_index("motif")
dg = pd.read_csv(D("dgh_graphene.csv"))
dg = dg.sort_values("dG_H", key=abs).drop_duplicates("motif").set_index("motif")
th = pd.read_csv(D("bench_thermo_pbe_d3.csv"))
mu = pd.read_csv(D("mu_co_janaf.csv")).set_index("T_K")
s2 = pd.read_csv(D("bench_stage2.csv"))
fd = pd.read_csv(D("el_fd.csv"))
hd = pd.read_csv(D("hse_probe_diag.csv"))
fe = pd.read_csv(D("stability_free_energy.csv"))
md = pd.read_csv(D("stability_s1_modes.csv"))
nl = pd.read_csv(D("stability_s2_nloss.csv"))
s2g = pd.read_csv(D("stability_s2_dg.csv"))
s2b = pd.read_csv(D("stability_s2b.csv"))
s3 = pd.read_csv(D("stability_s3.csv"))
s3g = pd.read_csv(D("stability_s3_gate.csv"))
EMPTY = {"Co-N3C:DV": "site_N3C_DV", "Co-N2OC:DV:NONC": "site_N2OC_DV_NONC"}
rows = []


def add(**k):
    rows.append({"value": None, "ref": None, "ref_label": "", "next_step": "", **k})


def bench(id_, quantity, system, reaction, rungs, status, next_step):
    """One row per rung from bench_stage1.csv, plus the rung closest to experiment."""
    t = b[(b.quantity == quantity) & (b.system == system)]
    best = t.loc[t["diff"].abs().idxmin()]
    for r in dict.fromkeys(list(rungs) + [best.rung]):
        x = t[t.rung == r].iloc[0]
        add(id=id_, block="R0 benchmark", reaction=reaction, quantity=quantity, system=system,
            method=RUNG[r] + (" (closest to exp)" if r == best.rung and r not in rungs else ""), value=x.dft,
            ref=x.exp, ref_label="experiment", unit=x.unit, status=status, next_step=next_step,
            source="data/bench_stage1.csv")


bench("B1", "Co + H2O -> CoO + H2", "reaction", "Co(hcp) + H2O(g) -> CoO + H2(g)", ["pbe_d3", "pbe"],
      "stage 1 done", "bulk Co: PBE-D3 + JANAF (no HSE06, decided 12-04); ΔrG(T) needs CoO phonons")
bench("B2", "N2 + 3 H2 -> 2 NH3", "reaction", "N2(g) + 3 H2(g) -> 2 NH3(g)", ["pbe_d3", "pbe"],
      "stage 1 done", "HSE06-D3 single point (SG15 NC); second H potential (SSSP) open")
bench("B3", "cohesive energy", "Co", "Co(g) -> Co(hcp), stage-1 atom", ["pbe_d3", "pbe"],
      "superseded by g0005 atom", "")
g = c[(c.quantity == "cohesive energy") & (c.setting == "PBE, Gaussian 0.0005 Ry")]  # converged integer atom
add(id="B3", block="R0 benchmark", reaction="Co(g) -> Co(hcp), integer small-σ atom (g0005)",
    quantity="cohesive energy", system="Co", method="PBE", value=g.dft.iloc[0], ref=g.ref.iloc[0],
    ref_label="ΔsubH(0 K), contains bulk ZPE", unit="eV/Co", status="done",
    next_step="bulk Co enters as μ_Co(T) = E_static + ZPE + JANAF (B6)", source="data/bench_checks.csv")
add(id="B3", block="R0 benchmark", reaction="Co(g) -> Co(hcp)", quantity="cohesive energy", system="Co",
    method="PAW PBE (Jana et al. JCP 149, 164703, 2018)", value=5.07, ref=4.47, ref_label="exp, ZPE/finite-T corr.",
    unit="eV/Co", status="literature (full text)", source="paper/method_validation_lit.md")
bench("B4", "E(fcc) - E(hcp)", "Co", "Co(fcc) -> Co(hcp)", ["pbe_d3", "pbe"], "stage 1 done",
      "no U (12-03); HSE06-D3 fails here (B7), bulk Co stays PBE-D3 (12-04)")
hp = b[b.rung == "hp"].iloc[0]
add(id="B5", block="R0 benchmark", reaction="linear-response U(Co) in CoO", quantity="U (one-shot)", system="CoO",
    method="hp.x", value=hp.dft, unit="eV", status="done; +U not used (12-03)", next_step="",
    source="data/bench_stage1.csv")
for T in (1000, 1300):  # stage 1b: gas reaction and bulk Co against experiment
    x = th[(th.quantity == "N2 + 3 H2 -> 2 NH3, Delta_r G") & (th.T_K == T)].iloc[0]
    add(id="B6", block="R0 benchmark", reaction="N2(g) + 3 H2(g) -> 2 NH3(g) at %d K" % T, quantity="ΔrG(T)",
        system="reaction", method="PBE-D3 harmonic + ideal gas", value=x.dft, ref=x.exp, ref_label="NIST-JANAF / ATcT",
        unit="eV", status="done (stage 1b)", next_step="error constant in T: it sits in the 0 K energy",
        source="data/bench_thermo_pbe_d3.csv")
for T in (1000, 1300):
    m = mu.loc[float(T)]
    add(id="B6", block="R0 benchmark", reaction="Co(cr) at %d K" % T, quantity="μ_Co(T) − E_static", system="Co",
        method="PBE-D3 harmonic phonons", value=m.harmonic_eV, ref=m.mu_minus_E_static_eV,
        ref_label="JANAF G(T)−H(0) + PBE-D3 ZPE", unit="eV/Co", status="done; JANAF adopted (12-03)",
        next_step="S1 takes μ_Co(T) from JANAF", source="data/mu_co_janaf.csv")
add(id="B6", block="R0 benchmark", reaction="Co(hcp) + H2O(g) -> CoO + H2(g)", quantity="ΔrG(T)", system="reaction",
    method="harmonic phonons + ideal gas", ref_label="NIST-JANAF", unit="eV", status="open (no CoO phonons yet)",
    source="paper/stability_plan.md")
H7 = {"Co + H2O -> CoO + H2": ("Co(hcp) + H2O(g) -> CoO + H2(g)", "reaction"),
      "N2 + 3 H2 -> 2 NH3": ("N2(g) + 3 H2(g) -> 2 NH3(g)", "reaction"),
      "cohesive energy": ("Co(g) -> Co(hcp)", "Co"), "E(fcc) - E(hcp)": ("Co(fcc) -> Co(hcp)", "Co")}
for q, (rx, sy) in H7.items():  # first HSE06-D3 try, GBRV USPP: kept as a record, not usable
    x = s2[(s2.quantity == q) & (s2.rung == "hse_d3")].iloc[0]
    add(id="B7", block="R0 benchmark", reaction=rx, quantity=q, system=sy,
        method="HSE06-D3 at PBE-D3 geometries, GBRV USPP", value=x.dft, ref=x.exp, ref_label="experiment",
        unit=x.unit, status="invalid (Fock energy of atom and bulk inconsistent; USPP + NLCC)",
        next_step="redo with SG15 NC", source="data/bench_stage2.csv")
fh = b[(b.quantity == "E(fcc) - E(hcp)") & (b.rung == "pbe_d3")].iloc[0]   # experiment (meV/Co)
for rung, label in (("hse_d3_nc_probe", "k 4×4×4 / q 2×2×2"), ("hse_d3_nc_qk", "q = k"),
                    ("hse_d3_nc_sm02", "degauss 0.02 Ry"), ("hse_d3_nc_k6", "k 6×6×6 / q 3×3×3")):
    x = hd[(hd.kind == "summary") & (hd.rung == rung) & (hd.quantity == "HSE06-D3 fcc - hcp estimate")].iloc[0]
    add(id="B7", block="R0 benchmark", reaction="Co(fcc) -> Co(hcp), " + label, quantity="E(fcc) - E(hcp)", system="Co",
        method="HSE06-D3 at PBE-D3 geometries, SG15 NC 80 Ry", value=x.value, ref=fh.exp, ref_label="experiment",
        unit="meV/Co", status="fails (wrong sign; several HSE06 solutions for fcc)",
        next_step="bulk Co at PBE-D3 + JANAF μ_Co (decided 12-04); HSE06-D3 only without bulk Co",
        source="data/hse_probe_diag.csv")

for s in SITES:
    add(id="F1", block="site", reaction="empty site + Co(bulk) -> Co@site", quantity="E_f", system=s,
        method="PBE-D3, Γ-relaxed, 3×3×1 SCF", value=st.loc[s, "E_f"], ref=0, ref_label="< 0: no driving force to cluster",
        unit="eV", status="done (Γ-relaxed)", next_step="superseded by the S0 value", source="data/stability_graphene.csv")
    add(id="F1", block="site", reaction="empty site + Co(bulk) -> Co@site", quantity="E_f", system=s,
        method="PBE-D3, S0 (3×3×1 tight relax)", value=fe[(fe.site == s) & (fe.T_K == 0)].E_f_eV.iloc[0], ref=0,
        ref_label="< 0: no driving force to cluster", unit="eV", status="done (S0)", next_step="0 K term of ΔG_f(T)",
        source="data/stability_free_energy.csv")
    add(id="F2", block="site", reaction="Co@site -> Co²⁺ + 2e⁻ + empty site", quantity="U_diss", system=s,
        method="PBE-D3 E_f + U0 (Greeley & Nørskov 2007)", value=st.loc[s, "U_diss"], ref=0,
        ref_label="> 0 V vs SHE: stable under HER", unit="V", status="done", source="data/stability_graphene.csv")
    f = fe[fe.site == s].set_index("T_K")
    S1_DATE = {"Co-N3C:DV": "12-06"}   # Co-N3C finished with the fixed-moment rerun fd_bare_3 (s1_fd.py fix)
    if f.dG_f_eV.notna().any():
        for T in (1000, 1300):
            add(id="F3", block="site", reaction="ΔG_f(T) = E_f − [μ_Co(T) − E_Co] + ΔF_vib(T) + ΔF_el(T) at %d K" % T,
                quantity="ΔG_f(%d K)" % T, system=s, method="PBE-D3 harmonic (Co + first shell), JANAF μ_Co, ΔF_el",
                value=f.loc[float(T), "dG_f_with_el_eV"], ref=0, ref_label="< 0: Co prefers the site over Co metal",
                unit="eV", status="done (%s)" % S1_DATE.get(s, "12-05"), next_step="configurational entropy; HSE06-D3 site differences",
                source="data/stability_free_energy.csv")
    else:
        add(id="F3", block="site", reaction="ΔG_f(T) = E_f − [μ_Co(T) − E_Co] + ΔF_vib(T) + ΔF_el(T)",
            quantity="ΔG_f(T)", system=s, method="PBE-D3 harmonic (Co + first shell), JANAF μ_Co, ΔF_el", unit="eV",
            status="running: fd_bare_2 done, fd_bare_1 running (job 26964653, 12 h)",
            next_step="s1_fd.py analyse once job 26964653 ends", source="data/stability_free_energy.csv")
    for sy in (s, EMPTY[s]):
        if sy in set(md.system):
            add(id="F3", block="site", reaction="vibrations of the S1 atoms", quantity="ZPE", system=sy,
                method="PBE-D3 finite differences ±0.01 Å, partial Hessian", value=md[md.system == sy].E_meV.sum() / 2000,
                unit="eV", status="done (%s; no imaginary or soft modes)" % S1_DATE.get(sy, "12-05"), next_step="enters ΔF_vib of ΔG_f(T)",
                source="data/stability_s1_modes.csv")
    x = fd[(fd.system == "dF_el %s - empty" % s.replace(":", "_")) & (fd.T_K == 1300)].iloc[0]
    add(id="F3", block="site", reaction="electronic part of ΔG_f at 1300 K", quantity="ΔF_el(site − empty)",
        system=s, method="PBE-D3 Fermi–Dirac smearing, 3×3×1 k", value=x.F_el_eV, unit="eV", status="done (12-03)",
        next_step="enters ΔG_f(T) in S1", source="data/el_fd.csv")
    for sy in (s, EMPTY[s]):
        for r in nl[nl.system == sy].itertuples():
            add(id="F4", block="site", reaction="site -> site−N%d + ½ N₂(g)" % r.removed_atom, quantity="ΔE_A", system=sy,
                method="PBE-D3, Γ relax + 3×3×1 SCF (stage A)", value=r.dE_A_eV,
                ref_label="N loss favoured when Δμ_N < −ΔE_A", unit="eV", status="done (stage A, 12-05)",
                next_step="" if sy != s else "ΔΔE vs empty site %+.2f eV" % r.ddE_vs_empty_eV,
                source="data/stability_s2_nloss.csv")
    for route, rid, rx in (("N2", "F4", "site -> site−N + ½ N₂(g), lowest product"),
                           ("NH3/H2 JANAF", "F5", "site + 3/2 H₂(g) -> site−N + NH₃(g), lowest product")):
        t = s2g[(s2g.system == s) & (s2g.route == route)]
        x = t.loc[t.dG_eV.idxmin()]
        add(id=rid, block="site", reaction=rx, quantity="min ΔG, 800–1050 °C", system=s,
            method="PBE-D3 stage A + ideal gas" + (" (JANAF NH₃)" if "JANAF" in route else ""), value=x.dG_eV, ref=0,
            ref_label="< 0: N loss favoured; minimum at %d °C, %s" % (
                x.T_C, "p_N2 %g bar" % x.p_N2_bar if route == "N2" else "p_NH3 %g, p_H2 %g bar" % (x.p_NH3_bar, x.p_H2_bar)),
            unit="eV", status="done (stage A, 12-05)", source="data/stability_s2_dg.csv")
    x = s2b[(s2b.system == s) & (s2b.start == "S0 moments")].iloc[0]
    add(id="F4", block="site", reaction="site -> site−N%d + ½ N₂(g), 3×3×1 tight relax vs S0" % x.removed_atom,
        quantity="ΔE (stage B1)", system=s, method="PBE-D3, S0 thresholds", value=x.dE_B1_eV, ref=x.dE_A_eV,
        ref_label="stage A value", unit="eV",
        status="done (12-05; stopped at max_seconds, energy settled; hs start gives the same state)",
        next_step="lowest ΔG in the next row; no frequencies or HSE06-D3 needed for S2",
        source="data/stability_s2b.csv")
    add(id="F4", block="site", reaction="site -> site−N + ½ N₂(g), lowest product, ΔE from stage B1",
        quantity="min ΔG (stage B1), 800–1050 °C", system=s, method="PBE-D3 stage B1 + ideal gas", value=x.dG_min_N2_eV,
        ref=0, ref_label="< 0: N loss favoured; same conditions as stage A (min over T, p_N2)", unit="eV",
        status="done (12-05)", next_step="S2 closed at PBE-D3 (NH₃/H₂ JANAF %.2f eV)" % x.dG_min_NH3_H2_JANAF_eV,
        source="data/stability_s2b.csv")
    add(id="F6", block="site", reaction="Co@site -> Co adatom next to empty site", quantity="E_escape", system=s,
        method="GFN-xTB (lower bound of barrier)", value=xt.loc[s, "E_escape"], ref=4.2,
        ref_label="1 h at 1000 °C (800 °C: 3.5), ν = 1e13 1/s", unit="eV", status="xTB done; DFT done (S3, 12-08)",
        next_step="see the DFT row (S3)", source="data/xtb_stability.csv")
    x = s3[s3.system == s].sort_values("dE_eV").iloc[0]
    g = s3g[s3g.system == s].set_index("T_C")
    add(id="F6", block="site", reaction="Co@site -> Co adatom on the C₆ hollow %.1f Å from the empty site" % x.Co_r_inplane_A,
        quantity="ΔE_escape (DFT)", system=s, method="PBE-D3, Γ relax + 3×3×1 SCF, Co fixed in plane (S3)",
        value=x.dE_eV, ref=g.loc[1050, "gate_eV"],
        ref_label="gate (lower bound of barrier): %.2f eV at 1000 °C / 1 h, %.2f eV at 1050 °C / 5 h; ν = 1e13 1/s + 0.5 eV"
                  % (g.loc[1000, "gate_eV"], g.loc[1050, "gate_eV"]), unit="eV",
        status="done (12-08; both spin starts same state, Co %.2f Å above the hollow, in-plane force %.3f Ry/bohr)"
               % (x.Co_height_A, x.F_Co_xy_Ry_bohr),
        next_step="%s; no NEB" % g.loc[1050, "verdict"], source="data/stability_s3.csv, data/stability_s3_gate.csv")
    add(id="F7", block="site", reaction="* + H⁺ + e⁻ -> H*", quantity="ΔG_H", system=s,
        method="PBE-D3 ΔE_H + 0.24 eV", value=dg.loc[s, "dG_H"], ref=0, ref_label="thermoneutral",
        unit="eV", status="done; harmonic correction planned", next_step="site-specific ZPE/TS (Heenen feedback)",
        source="data/dgh_graphene.csv")

out = pd.DataFrame(rows)
out.insert(0, "key", out.id + "." + (out.groupby("id").cumcount() + 1).astype(str))  # unique row key
out = out[["key", "id", "block", "reaction", "quantity", "system", "method", "value", "ref", "ref_label",
                          "unit", "status", "next_step", "source"]]
out.to_csv(D("reactions_overview.csv"), index=False, float_format="%.4f")
print(out[["id", "system", "method", "value", "ref", "unit", "status"]].to_string(index=False))
