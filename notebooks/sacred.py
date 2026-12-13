import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="SACred", css_file="sac_pitch.css",
                 html_head_file="sac_explorer_head.html")


@app.cell
def _():
    import base64
    import io
    import json
    import os

    import altair as alt
    import marimo as mo
    import numpy as np
    import pandas as pd

    @alt.theme.register("sac", enable=True)
    def _sac_theme():
        # mid-tone text so the charts read on the light and on the dark marimo theme
        _ink, _muted, _grid = "#5d6b70", "#7d8b91", "#e1e7ea"
        return {"config": {
            "background": "transparent", "font": "Source Sans 3", "view": {"stroke": None},
            "axis": {"labelColor": _muted, "titleColor": _ink, "gridColor": _grid, "domainColor": "#c9d2d6",
                     "tickColor": "#c9d2d6", "labelFontSize": 12, "titleFontSize": 12, "titleFontWeight": 600},
            "legend": {"labelColor": _muted, "titleColor": _ink, "labelFontSize": 12, "titleFontSize": 12},
            "title": {"font": "Newsreader", "fontSize": 16, "color": _ink}}}

    def pretty(motif):
        """Fe-NS2:SV -> Fe–NS₂; arrangement labels dropped."""
        return motif.split(":")[0].replace("-", "–", 1).translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))

    METALS = ["Fe", "Co", "Ni", "Cu", "Zn", "Mn", "Mo", "W", "V", "Cr", "Ru", "Pt"]
    COLORS = ["#c4682f", "#3f6fc0", "#3f9a6a", "#1f8f8a", "#7a8796", "#b0427a", "#8a68b0", "#5d5a93", "#b28a12",
              "#6b7f2a", "#a5523f", "#6f7c86"]
    metal_color = alt.Scale(domain=METALS, range=COLORS)
    return alt, base64, io, json, metal_color, mo, np, os, pd, pretty


@app.cell
def _(base64, io, json, mo, os, pd):
    # On GitHub Pages (WebAssembly) the files sit in notebooks/public/ next to the page (copied there by the Pages
    # workflow); locally they are read from data/, notebooks/assets/ and site/.
    _loc = mo.notebook_location()
    WEB = str(_loc).startswith("http")
    _root = os.path.dirname(str(mo.notebook_dir())) if not WEB else ""
    _dirs = [os.path.join(_root, d) for d in ("data", "notebooks/assets", "site")]

    def src(name):
        if WEB:
            return str(_loc / "public" / name)
        return next(os.path.join(d, name) for d in _dirs if os.path.exists(os.path.join(d, name)))

    def embed(name, mime):
        """URL on the web, data URI locally (so a static export carries the file too)."""
        if WEB:
            return "public/" + name
        return "data:%s;base64,%s" % (mime, base64.b64encode(open(src(name), "rb").read()).decode())

    def text(name):
        # fetched by hand on the web: GitHub Pages serves gzip, the browser unpacks it, and pandas would try again
        if WEB:
            from pyodide.http import open_url
            return io.StringIO(open_url(src(name)).read())
        return src(name)

    def csv_opt(name):
        """A table from data/ (public/ on the web) that may not exist yet (later iterations): None if missing."""
        if WEB:
            from js import XMLHttpRequest
            _r = XMLHttpRequest.new()
            _r.open("GET", src(name), False)
            _r.send(None)
            return pd.read_csv(io.StringIO(_r.responseText)) if _r.status == 200 else None
        _p = os.path.join(_root, "data", name)
        return pd.read_csv(_p) if os.path.exists(_p) else None

    def vjson(rel, optional=False):
        """SACred viewer data (site/viewer/export.py): site/viewer/public/data/ locally, public/viewer_data/ on the web.
        optional: None if the file is missing."""
        try:
            if WEB:
                from pyodide.http import open_url
                return json.loads(open_url(str(_loc / "public" / "viewer_data" / rel)).read())
            with open(os.path.join(_root, "site", "viewer", "public", "data", rel)) as _f:
                return json.load(_f)
        except Exception:
            if optional:
                return None
            raise

    dgh = pd.read_csv(text("dgh_graphene.csv"))
    stab = pd.read_csv(text("stability_graphene.csv"))
    xtb = pd.read_csv(text("xtb_scan.csv"))
    offsets = pd.read_csv(text("xtb_offsets.csv"))
    supports = pd.read_csv(text("xtb_supports.csv"))
    reactions = pd.read_csv(text("xtb_reactions.csv"))
    literature = pd.read_json(text("literature_check_final.json"))
    gallery = pd.read_json(text("gallery.json"), typ="series").to_dict()
    assets = {"logo": embed("sacred_logo.webp", "image/webp"), "md": embed("md_pyrolysis_1500K.mp4", "video/mp4"),
              "zoom": src("zoom_viewer.html") if WEB else open(src("zoom_viewer.html")).read()}
    return WEB, assets, csv_opt, dgh, gallery, literature, offsets, reactions, stab, supports, vjson, xtb


@app.cell
def _(dgh, pd, pretty, stab):
    # one DFT value per motif: the H position closest to the optimum, with the metal's formation energy if computed
    _d = (dgh.dropna(subset=["dG_H"]).assign(a=lambda d: d.dG_H.abs()).sort_values("a").drop_duplicates("motif")
          .drop(columns=["E_f", "U_diss"], errors="ignore"))
    dft = _d.merge(stab[["motif", "E_f", "U_diss"]], on="motif", how="left")
    dft = dft.assign(site=dft.motif.map(pretty), metal=dft.motif.str.split("-").str[0],
                     H_on=dft.state.map({"H_M": "metal", "H_S": "S donor"}).fillna(dft.state),
                     stability=pd.Series(pd.NA, index=dft.index, dtype="object"))
    dft.loc[dft.E_f.notna(), "stability"] = "prefers metal particles"
    dft.loc[dft.E_f < 0, "stability"] = "holds its metal (E_f < 0)"
    dft.loc[(dft.E_f < 0) & (dft.U_diss > 0), "stability"] = "holds its metal, also in water (U_diss > 0)"
    dft["stability"] = dft.stability.fillna("not computed")
    n_usable = int((dft.dG_H.round(2).abs() <= 0.2).sum())
    return dft, n_usable


@app.cell
def _(assets, dft, mo, n_usable, page, xtb):
    _facts = [("291,977", "metal sites from the Protein Data Bank"),
              (f"{xtb.motif.nunique():,}", "single-atom sites in the xTB funnel"),
              (str(len(dft)), "sites refined with DFT"),
              (str(n_usable), "usable motifs for H₂ evolution (preliminary)")]
    _tiles = "".join(f'<div class="sac-fact{" good" if k == 3 else ""}"><b>{v}</b><span>{t}</span></div>'
                     for k, (v, t) in enumerate(_facts))
    _brand = mo.Html(f"""<header class="sac-hero"><div class="pt-brand"><img src="{assets['logo']}" alt="SACred logo">
      <div><div class="sac-eyebrow">SACred · bioinspired single-atom catalysts from the PDB</div></div></div></header>""")
    _hero = mo.Html(f"""
    <header class="sac-hero">
      <div class="pt-brand"><img src="{assets['logo']}" alt="SACred logo"><div>
      <div class="sac-eyebrow">SACred · bioinspired single-atom catalysts from the PDB</div>
      <h1>Turning enzyme active sites into usable single-atom catalysts</h1></div></div>
      <p class="sac-lede">An agentic AI pipeline and open dataset: every metal site in the Protein Data Bank is reduced
      to its first coordination shell, rebuilt as a single-atom site in graphene, MoS₂ or silica, screened with
      GFN2-xTB and refined with DFT, for activity and for survival in synthesis. This notebook lets you browse the
      results. All values are hackathon drafts that need expert checking.</p>
      <div class="sac-facts">{_tiles}</div>
    </header>""")
    _hero if page.value == "Overview" else _brand
    return


@app.cell
def _(mo):
    # Tab bar. Each display cell shows its output only on its tab, and the UI elements live in cells that do not
    # depend on the tab, so switching tabs keeps their values. Open a tab directly with ?tab=viewer or ?tab=benchmarks.
    _tabs = {"Overview": "", "3D viewer": "", "Benchmarks": ""}
    _q = {"viewer": "3D viewer", "benchmarks": "Benchmarks"}.get(str(mo.query_params().get("tab") or "").lower(), "Overview")
    page = mo.ui.tabs(_tabs, value=_q)
    page
    return (page,)


@app.cell
def _(WEB, assets, mo, page):
    _zoom = (mo.Html(f'<iframe src="{assets["zoom"]}" style="width:100%;height:820px;border:0"></iframe>') if WEB else
             mo.iframe('<!doctype html><html data-theme="light"><meta charset="utf-8"><meta name="viewport" '
                       'content="width=device-width, initial-scale=1">' + assets["zoom"], height="820px"))
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">1 · From enzyme to catalyst</div>'
                '<h2>Every metal site of the PDB as a template</h2><p class="pt-lede">Press Play: from the whole enzyme '
                'to its active site, to the first coordination shell, and to the same metal as a single-atom site on '
                'graphene, MoS₂ and silica.</p></section>'),
        _zoom], gap=0.4)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(mo, page):
    _out = mo.Html("""
    <section class="pt-section">
      <div class="pt-kicker">2 · The pipeline</div>
      <h2>From protein structures to a shortlist</h2>
      <div class="pt-flow pt-steps">
        <div class="pt-card"><h3>Protein Data Bank</h3><p>every metal site, reduced to its first coordination shell</p></div>
        <span class="pt-arrow">→</span>
        <div class="pt-card"><h3>Descriptor funnel</h3><p>each shell rebuilt in a support; GFN2-xTB and cheap
          descriptors for activity and stability</p></div>
        <span class="pt-arrow">→</span>
        <div class="pt-card"><h3>DFT</h3><p>the best candidates refined with Quantum ESPRESSO (PBE-D3)</p></div>
        <span class="pt-arrow">→</span>
        <div class="pt-card"><h3>Learning from DFT</h3><p>the DFT data calibrate the xTB screen and train a MACE
          force field</p></div>
        <span class="pt-arrow">→</span>
        <div class="pt-card"><h3>Literature agents</h3><p>Valency agents check what has been reported and benchmark
          the models</p></div>
      </div>
    </section>""")
    _out if page.value == "Overview" else None
    return


@app.cell
def _(dft, mo):
    window = mo.ui.slider(0.1, 1.0, step=0.05, value=0.2, label="Target window |ΔG_H| ≤", show_value=True)
    metals = mo.ui.multiselect(sorted(dft.metal.unique()), value=sorted(dft.metal.unique()), label="Metals")
    return metals, window


@app.cell
def _(metals, mo, page, window):
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">3 · Hydrogen evolution on graphene (DFT)</div>'
                '<h2>Which motifs bind hydrogen near the optimum, and keep their metal?</h2><p class="pt-lede">'
                'ΔG_H close to 0 eV makes a good H₂ evolution site. The colour shows the stability test: a negative '
                'formation energy E_f means the metal prefers the site over a metal particle; U_diss &gt; 0 means it '
                'also resists dissolution. Hover a point for the motif.</p></section>'),
        mo.hstack([metals, window], justify="start", gap=2)], gap=0.6)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(alt, dft, metals, mo, page, window):
    _d = dft[dft.metal.isin(metals.value)]
    _w = window.value
    _band = alt.Chart().mark_rect(color="#dcefe4", opacity=0.6).encode(y=alt.datum(-_w), y2=alt.datum(_w))
    _stab = alt.Scale(domain=["holds its metal, also in water (U_diss > 0)", "holds its metal (E_f < 0)",
                              "prefers metal particles", "not computed"],
                      range=["#2f6b4f", "#7fb89a", "#c4682f", "#b5bfc3"])
    _pts = alt.Chart(_d).mark_circle(size=90, opacity=0.9, stroke="white", strokeWidth=1.5).encode(
        x=alt.X("metal:N", title=None, sort=sorted(dft.metal.unique()), axis=alt.Axis(labelAngle=0),
                scale=alt.Scale(paddingInner=0.4)),
        xOffset=alt.XOffset("jitter:Q"),
        y=alt.Y("dG_H:Q", title="ΔG_H (eV)", scale=alt.Scale(domain=[-1.5, 1.5], clamp=True, nice=False)),
        color=alt.Color("stability:N", scale=_stab, title="Stability",
                        legend=alt.Legend(orient="bottom", columns=2)),
        tooltip=[alt.Tooltip("site:N", title="motif"), alt.Tooltip("dG_H:Q", format="+.2f", title="ΔG_H (eV)"),
                 alt.Tooltip("H_on:N", title="H on"), alt.Tooltip("E_f:Q", format="+.2f", title="E_f (eV)"),
                 alt.Tooltip("U_diss:Q", format="+.2f", title="U_diss (V)"),
                 alt.Tooltip("enzyme:N", title="origin")],
    ).transform_calculate(jitter="random()")
    _chart = alt.layer(_band, _pts, data=_d).properties(width="container", height=360)
    _near = (_d[_d.dG_H.round(2).abs() <= _w + 1e-9].sort_values("dG_H", key=abs)
             [["site", "dG_H", "H_on", "E_f", "U_diss", "stability", "enzyme"]]
             .rename(columns={"site": "motif", "dG_H": "ΔG_H (eV)", "H_on": "H on", "E_f": "E_f (eV)",
                              "U_diss": "U_diss (V)", "enzyme": "origin"}).round(2))
    _out = mo.vstack([mo.ui.altair_chart(_chart, chart_selection=False, legend_selection=False),
               mo.md(f"**{len(_near)} motifs** within ±{_w:.2f} eV (values rounded to 0.01 eV):"),
               mo.ui.table(_near, selection=None, page_size=10, show_column_summaries=False)], gap=0.6)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(mo, offsets, page, pretty, xtb):
    # calibrated xTB: raw GFN2-xTB ΔG_H plus a per-metal offset fitted to the DFT pairs (H on S: one offset)
    _used = offsets[offsets.used]
    _off_m = dict(zip(_used[_used.state == "H_M"].metal, _used[_used.state == "H_M"].offset))
    _off_s = float(_used[_used.state == "H_S"].offset.iloc[0])
    _x = xtb[xtb.converged.astype(bool)].copy()
    _x["metal"] = _x.motif.str.split("-").str[0]
    _x["offset"] = [(_off_m.get(m) if s == "H_M" else _off_s) for m, s in zip(_x.metal, _x.state)]
    _x["dG_H_cal"] = _x.dG_H + _x.offset
    funnel = (_x.dropna(subset=["dG_H_cal"]).assign(a=lambda d: d.dG_H_cal.abs()).sort_values("a")
              .drop_duplicates("motif"))
    funnel = funnel.assign(site=funnel.motif.map(pretty),
                           arrangement=funnel.motif.str.split(":").str[1:].str.join(" "),
                           origin=funnel.source.map({"scan": "enzyme first shell", "library": "systematic library"}),
                           H_on=funnel.state.map({"H_M": "metal", "H_S": "S donor"}))
    n_xtb = xtb.motif.nunique()
    _loo = _used[_used.state == "H_M"].set_index("metal").loo_mae.round(2).to_dict()
    _out = mo.Html(f"""<section class="pt-section"><div class="pt-kicker">4 · The xTB funnel</div>
      <h2>{n_xtb:,} graphene sites, screened in minutes each</h2>
      <p class="pt-lede">GFN2-xTB relaxes every site with and without H. A per-metal offset fitted to the DFT values
      calibrates it; the leave-one-out error is about 0.1–0.5 eV (Co {_loo.get('Co')}, Fe {_loo.get('Fe')},
      Cu {_loo.get('Cu')}, Ni {_loo.get('Ni')}, Zn {_loo.get('Zn')} eV), so the funnel ranks, the DFT decides. Below:
      the {len(funnel):,} converged sites whose metal has a calibration. Sites come from enzyme first shells or from a
      systematic library of all N/S/O/C arrangements.</p></section>""")
    _out if page.value == "Overview" else None
    return (funnel,)


@app.cell
def _(alt, funnel, metal_color, mo, page):
    _counts = (funnel.assign(near=funnel.dG_H_cal.abs() <= 0.3)
               .groupby(["metal", "origin"]).near.mean().mul(100).round(0).reset_index(name="share"))
    _bars = alt.Chart(_counts).mark_bar(cornerRadiusEnd=4, height=12).encode(
        y=alt.Y("metal:N", title=None, sort="-x"),
        yOffset=alt.YOffset("origin:N"),
        x=alt.X("share:Q", title="share of sites within ±0.3 eV (%)"),
        color=alt.Color("origin:N", title="Sites from", scale=alt.Scale(range=["#2c6bd3", "#b5bfc3"]),
                        legend=alt.Legend(orient="bottom")),
        tooltip=["metal", "origin", alt.Tooltip("share:Q", title="% near optimum")],
    ).properties(width="container", height=alt.Step(30))
    _tbl = (funnel[["site", "arrangement", "metal", "origin", "H_on", "dG_H_cal"]]
            .rename(columns={"site": "motif", "H_on": "H on", "dG_H_cal": "ΔG_H calibrated (eV)"})
            .round(2).sort_values("ΔG_H calibrated (eV)", key=abs))
    _out = mo.vstack([
        mo.ui.tabs({"Share near the optimum": mo.ui.altair_chart(_bars, chart_selection=False,
                                                                  legend_selection=False),
                    "All sites (search and filter)": mo.ui.table(_tbl, selection=None, page_size=12)}),
        mo.Html('<p class="pt-note">Do enzyme shells do better than arbitrary arrangements? For Cu, Ni and Zn they '
                'do; on partial data this is a hint, not a result.</p>')], gap=0.4)
    _ = metal_color
    _out if page.value == "Overview" else None
    return


@app.cell
def _(alt, mo, page, supports):
    # calibrated xTB on the other supports, only where a per-metal calibration exists
    _s = supports[(supports.state == "H_M") & supports.dG_H_offset.notna()].copy()
    _s["support"] = _s.support.map({"MoS2": "MoS₂", "SiO2": "silica"})
    _base = alt.Chart(_s).encode(x=alt.X("metal:N", title=None, axis=alt.Axis(labelAngle=0)),
                                 y=alt.Y("support:N", title=None, axis=alt.Axis(labelFontSize=13, labelPadding=8)))
    _heat = _base.mark_rect(cornerRadius=4, stroke="white", strokeWidth=2).encode(
        color=alt.Color("dG_H_offset:Q", title="ΔG_H, eV", legend=alt.Legend(gradientLength=100),
                        scale=alt.Scale(scheme="blueorange", domainMid=0, domain=[-1.6, 1.6], clamp=True)),
        tooltip=["support", "metal", alt.Tooltip("dG_H_offset:Q", format="+.2f", title="ΔG_H calibrated (eV)")])
    _txt = _base.mark_text(fontSize=12, font="IBM Plex Mono").encode(
        text=alt.Text("dG_H_offset:Q", format="+.2f"),
        color=alt.condition("abs(datum.dG_H_offset) > 0.9", alt.value("white"), alt.value("#1c2427")))
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">5 · Beyond graphene</div>'
                '<h2>The same metals on MoS₂ and silica</h2><p class="pt-lede">Enzyme sites mapped onto MoS₂ (a metal '
                'on three S of the sheet, like the Fe of an Fe–S cluster) and silica (siloxide O, like the water and '
                'carboxylate O of carbonic anhydrase or ferritin). Calibrated xTB with H on the metal; white is the '
                'optimum. On MoS₂, Fe is confirmed by DFT.</p></section>'),
        mo.ui.altair_chart((_heat + _txt).properties(width="container", height=130), chart_selection=False,
                           legend_selection=False)], gap=0.4)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(mo):
    reaction = mo.ui.dropdown(
        {"O₂ reduction (limiting potential, higher is better)": "U_ORR_cal",
         "CO₂ → CO": "U_CO", "CO₂ → formate": "U_HCOOH", "N₂ → NH₃": "U_NRR"},
        value="O₂ reduction (limiting potential, higher is better)", label="Reaction")
    return (reaction,)


@app.cell
def _(mo, page, reaction):
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">6 · Other reactions</div>'
                '<h2>O₂, CO₂ and N₂ on the same sites</h2><p class="pt-lede">The intermediates of each reaction on '
                'every graphene candidate, with GFN2-xTB. These are trends: for O₂ reduction, our DFT check on Co–N₄ '
                'reproduces the published 0.93 V.</p></section>'),
        reaction], gap=0.6)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(alt, metal_color, mo, page, pretty, reaction, reactions):
    _c = reaction.value
    _r = (reactions[(reactions.kind == "graphene") & ~reactions.calibration_only.astype(bool)]
          .dropna(subset=[_c]).nlargest(15, _c))
    _r = _r.assign(motif=_r.site.map(pretty) + "  " + _r.site.str.split(":").str[2].fillna(""))
    _chart = alt.Chart(_r).mark_bar(cornerRadiusEnd=4, height=14).encode(
        y=alt.Y("motif:N", sort="-x", title=None),
        x=alt.X(f"{_c}:Q", title="limiting potential (V vs RHE)"),
        color=alt.Color("metal:N", scale=metal_color, legend=None),
        tooltip=[alt.Tooltip("motif:N"), alt.Tooltip(f"{_c}:Q", format="+.2f", title="U_L (V)"),
                 alt.Tooltip("dG_H:Q", format="+.2f", title="ΔG_H (eV)")],
    ).properties(width="container", height=alt.Step(22))
    mo.ui.altair_chart(_chart, chart_selection=False, legend_selection=False) if page.value == "Overview" else None
    return


@app.cell
def _(gallery, mo, page):
    # six motifs from enzyme to catalyst as small 3D models (site/gallery.py); the marks are preliminary
    import json as _json
    _cards = [
        ("fe_s2c", "Nitrogenase FeMo-cofactor", "Fe–S₂C", "graphene · H₂ evolution", "yes", "no", "yes", "Fe"),
        ("fe_ns2", "Fe–S cluster with a His ligand", "Fe–NS₂", "graphene · H₂ evolution", "yes", "no", "yes", "Fe"),
        ("co_silica", "Carbonic anhydrase, Co form", "Co–O₃", "silica · H₂ evolution", "close", "open", "open", "Co"),
        ("fe_mos2", "Fe of an Fe–S cluster", "Fe–S₃", "MoS₂ · H₂ evolution", "yes", "open", "open", "Fe"),
        ("cu_n3", "Cytochrome c oxidase CuB, laccase", "Cu–N₃", "graphene · H₂ evolution", "yes", "no", "no", "Cu"),
        ("co_n2oc", "Metal environment in the PDB", "Co–N₂OC", "graphene · H₂ evolution", "yes", "yes", "yes", "Co"),
    ]
    _mark = {"yes": ("✓", "ok"), "no": ("✗", "no"), "open": ("–", "open"), "close": ("≈", "open")}

    def _chip(label, state):
        sym, cls = _mark[state]
        return f'<span class="chip {cls}">{sym} {label}</span>'

    _html = "".join(
        f'<div class="card"><div class="mol" id="m-{k}"></div><div class="from">{s}</div><div class="arrow">↓</div>'
        f'<div class="to">{m}</div><div class="where">{w}</div>'
        f'<div class="chips">{_chip("active", a)}{_chip("holds its metal", h)}{_chip("new", n)}</div></div>'
        for k, s, m, w, a, h, n, _ in _cards)
    _metals = {c[0]: c[-1] for c in _cards}
    _page = f"""<!doctype html><html><head><meta charset="utf-8">
    <link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Newsreader:opsz,wght@6..72,600&family=Source+Sans+3:wght@400;600&display=swap">
    <style>
      body {{ margin: 0; font-family: "Source Sans 3", system-ui, sans-serif; color: #1c2427; background: transparent; }}
      .grid {{ display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 12px; }}
      @media (max-width: 640px) {{ .grid {{ grid-template-columns: 1fr; }} }}
      .card {{ background: #fff; border: 1px solid #d3dbde; border-radius: 10px; padding: 10px 12px 12px; text-align: center; }}
      .mol {{ position: relative; width: 100%; height: 170px; }}
      .from {{ font-size: 0.86rem; color: #59666b; margin-top: 4px; }}
      .arrow {{ color: #9aa5ab; line-height: 1; }}
      .to {{ font-family: "Newsreader", Georgia, serif; font-size: 1.3rem; font-weight: 600; }}
      .where {{ font-size: 0.82rem; color: #59666b; margin-bottom: 8px; }}
      .chips {{ display: flex; flex-wrap: wrap; gap: 4px; justify-content: center; }}
      .chip {{ font-size: 0.74rem; padding: 1px 8px; border-radius: 999px; font-weight: 600; }}
      .chip.ok {{ background: #dcefe4; color: #2f6b4f; }}
      .chip.no {{ background: #f6e1de; color: #9c3a2c; }}
      .chip.open {{ background: #eef1f2; color: #59666b; }}
    </style>
    <script src="https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"></script></head>
    <body><div class="grid">{_html}</div>
    <script>
      const XYZ = {_json.dumps(gallery)}, METAL = {_json.dumps(_metals)};
      const COL = {{Fe: "#c4682f", Co: "#3f6fc0", Cu: "#1f8f8a", Ni: "#3f9a6a"}};
      for (const k in XYZ) {{
        const v = $3Dmol.createViewer(document.getElementById("m-" + k), {{backgroundColor: "white", antialias: true}});
        v.addModel(XYZ[k], "xyz");
        v.setStyle({{}}, {{stick: {{radius: 0.13, colorscheme: "Jmol"}}, sphere: {{scale: 0.22, colorscheme: "Jmol"}}}});
        v.setStyle({{elem: "C"}}, {{stick: {{radius: 0.13, color: "#5d6b70"}}, sphere: {{scale: 0.2, color: "#5d6b70"}}}});
        v.setStyle({{elem: METAL[k]}}, {{stick: {{radius: 0.13, color: COL[METAL[k]]}}, sphere: {{scale: 0.42, color: COL[METAL[k]]}}}});
        v.setStyle({{elem: "Mo"}}, {{stick: {{radius: 0.13, color: "#8a68b0"}}, sphere: {{scale: 0.26, color: "#8a68b0"}}}});
        v.zoomTo(); v.rotate(-58, "x"); v.rotate(18, "y"); v.zoom(1.2); v.render();
      }}
    </script></body></html>"""
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">7 · Gallery</div><h2>Six motifs from enzyme to '
                'catalyst</h2><p class="pt-lede">Each card goes from the enzyme site to the catalyst motif we computed '
                '(relaxed structure, H on the metal; drag to rotate). The marks are preliminary.</p></section>'),
        mo.iframe(_page, height="640px")], gap=0.4)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(assets, mo, page):
    _out = mo.Html(f"""
    <section class="pt-section pt-md">
      <div class="pt-kicker">8 · Will it survive synthesis?</div>
      <h2>Pyrolysis with a machine-learned force field</h2>
      <p class="pt-lede">Many motifs bind hydrogen well, but most would lose their metal during pyrolysis. A MACE force
      field fine-tuned on our DFT frames simulates it at 1500 K: the weak site (Zn–NS₂) loses its metal within a
      fraction of a picosecond, while Co–N₂OC keeps all four donors over 5 ps, as the escape barriers predicted.</p>
      <video src="{assets['md']}" autoplay loop muted playsinline controls></video>
    </section>""")
    _out if page.value == "Overview" else None
    return


@app.cell
def _(literature, mo, page, pd, pretty):
    _label = {"reported_experimental": "made before", "related_only": "only related sites reported",
              "not_found": "no report found"}
    _lit = pd.DataFrame({
        "motif": literature.motif.map(pretty),
        "ΔG_H (eV)": literature.dg,
        "verdict": [_label.get(v["verdict"], v["verdict"]) for v in literature.verdict],
        "closest report": [next((f'{c["title"]} ({c["year"]})' for c in v["closest"]), "") for v in literature.verdict],
        "H₂ evolution reported?": [v["her_reported"] for v in literature.verdict],
    })
    _out = mo.vstack([
        mo.Html('<section class="pt-section"><div class="pt-kicker">9 · Literature check</div><h2>What is new?</h2>'
                '<p class="pt-lede">Multi-agent literature screen on Valency: Claude Haiku triages titles, Claude Sonnet '
                'judges abstracts and tries to refute novelty claims, Claude Opus reads the flagged papers in full. '
                'Final check of the near-optimal DFT motifs:</p></section>'),
        mo.ui.table(_lit, selection=None, show_column_summaries=False, wrapped_columns=["closest report",
                                                                                        "H₂ evolution reported?"])],
        gap=0.4)
    _out if page.value == "Overview" else None
    return


@app.cell
def _(mo, page):
    _out = mo.Html("""
    <section class="pt-section">
      <div class="pt-kicker">10 · Data and code</div>
      <h2>Open dataset, open pipeline</h2>
      <div class="pt-grid">
        <div class="pt-card"><h3>Dataset (Zenodo)</h3><p>Every PDB metal site with its first shell, the support
          mappings, all xTB and DFT results, and about 11,000 DFT and 5,000 xTB structures with energies and forces for
          force-field training. Database and tables CC BY 4.0, structures CC0.</p></div>
        <div class="pt-card"><h3>Code (this repository)</h3><p>PDB sweep, structure builders, xTB screens, Quantum
          ESPRESSO inputs, analysis, database and these notebooks. MIT licence. Run this notebook locally with
          <code>marimo run notebooks/sacred.py</code>.</p></div>
        <div class="pt-card"><h3>Built with AI</h3><p>Claude Opus in Claude Code wrote and ran the pipeline; Valency
          literature agents; a MACE-MP-0 force field fine-tuned on our DFT. The scientific decisions and checks are
          ours.</p></div>
      </div>
    </section>
    <p class="pt-foot">SACred · hackathon release, October 2026. Every number is a draft and needs expert checking.
    Structures from the RCSB PDB (CC0); quantum chemistry with GFN2-xTB (tblite) and Quantum ESPRESSO.</p>""")
    _out if page.value == "Overview" else None
    return


@app.cell
def _(mo):
    # 3D structure widget of the viewer tab: 3Dmol.js in an anywidget. Frame stepping, mode animation, colour by
    # magnetic moment, hover labels, distances and the energy trace all run in the browser (no Python round trip).
    import anywidget
    import traitlets

    _ESM = r"""
    const SRC = "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js";
    function lib() {
      if (window.$3Dmol) return Promise.resolve(window.$3Dmol);
      window.__sac3Dmol = window.__sac3Dmol || new Promise((ok, bad) => {
        const s = document.createElement("script");
        s.src = SRC; s.onload = () => ok(window.$3Dmol); s.onerror = () => bad(new Error("3Dmol.js did not load"));
        document.head.appendChild(s);
      });
      return window.__sac3Dmol;
    }
    const CSS = `
      .m3d { font: 13px/1.4 "Source Sans 3", system-ui, sans-serif; color: var(--sac-ink, #1c2427); }
      .m3d-view { position: relative; width: 100%; border: 1px solid var(--sac-rule, #d3dbde); border-radius: 8px;
                  overflow: hidden; background: var(--sac-surface, #fff); }
      .m3d-bar { display: flex; flex-wrap: wrap; gap: 6px 10px; align-items: center; margin-top: 8px; }
      .m3d-bar button { font: inherit; border: 1px solid var(--sac-rule, #d3dbde); background: var(--sac-surface, #fff);
                        color: inherit; border-radius: 6px; padding: 1px 10px; cursor: pointer;
                        flex: 0 0 auto; width: auto; }
      .m3d-bar button.on { background: var(--sac-accent, #2c6bd3); border-color: var(--sac-accent, #2c6bd3); color: #fff; }
      .m3d-bar input[type=range] { flex: 1 1 140px; accent-color: var(--sac-accent, #2c6bd3); }
      .m3d-lbl { font-family: "IBM Plex Mono", ui-monospace, monospace; font-size: 12px; color: var(--sac-muted, #59666b); }
      .m3d-spark { width: 100%; height: 70px; display: block; margin-top: 6px; cursor: pointer; }
      .m3d-info, .m3d-legend { font-size: 12px; color: var(--sac-muted, #59666b); margin-top: 4px; }
      .m3d-legend i { display: inline-block; width: 16px; height: 3px; vertical-align: middle; margin: 0 4px 0 10px; }
      .m3d-legend b { display: inline-block; width: 9px; height: 9px; border-radius: 50%; vertical-align: middle; margin: 0 4px 0 10px; }
      .m3d-grad { display: inline-block; width: 110px; height: 8px; vertical-align: middle; border-radius: 4px; margin: 0 6px;
                  background: linear-gradient(90deg, rgb(59,130,246), rgb(170,175,185), rgb(239,68,68)); }`;
    const GREY = [170, 175, 185], RED = [239, 68, 68], BLUE = [59, 130, 246], CARBON = "#5d6b70";
    const mix = (a, b, t) => "rgb(" + a.map((v, i) => Math.round(v + (b[i] - v) * t)).join(",") + ")";
    const sgn = (x, d = 2) => (x == null ? "–" : (x >= 0 ? "+" : "−") + Math.abs(x).toFixed(d));

    function render({ model, el }) {
      const get = (k) => model.get(k);
      el.innerHTML = `<style>${CSS}</style><div class="m3d"><div class="m3d-view"></div><div class="m3d-bar"></div>
        <svg class="m3d-spark"></svg><div class="m3d-legend"></div><div class="m3d-info"></div></div>`;
      const view = el.querySelector(".m3d-view"), bar = el.querySelector(".m3d-bar"), spark = el.querySelector(".m3d-spark"),
            legend = el.querySelector(".m3d-legend"), info = el.querySelector(".m3d-info");
      view.style.height = get("height") + "px";
      let viewer = null, idx = 0, colorBy = "element", amp = 0.3, phase = 0, timer = null, raf = null, picked = [], fresh = true;
      const n = () => get("frames").length;

      function coords() {
        const f = get("frames")[idx], m = get("mode");
        if (!m.length) return f;
        const s = amp * Math.sin(phase);
        return f.map((v, i) => v + s * m[i]);
      }
      function colorFn() {
        const own = get("colors"), mm = get("moments");
        if (colorBy === "moment" && mm.length) {
          const top = Math.max(0.3, ...mm.map(Math.abs));
          return (a) => mix(GREY, mm[a.index] >= 0 ? RED : BLUE, Math.min(1, Math.abs(mm[a.index]) / top));
        }
        return (a) => (own[a.index] ? own[a.index] : a.elem === "C" ? CARBON : window.$3Dmol.elementColors.Jmol[a.elem] ?? "#c88");
      }
      function label(a) {
        const mm = get("moments"), al = get("atom_labels");
        let t = a.elem + (a.index + 1);
        if (mm.length) t += " · " + sgn(mm[a.index]) + " μB";
        if (al.length && al[a.index]) t += " · " + al[a.index];
        return t;
      }
      function draw() {
        if (!viewer) return;
        const sym = get("symbols"), p = coords(), focus = get("focus");
        let xyz = sym.length + "\n\n";
        for (let i = 0; i < sym.length; i++) xyz += `${sym[i]} ${p[3 * i]} ${p[3 * i + 1]} ${p[3 * i + 2]}\n`;
        const keep = fresh ? null : viewer.getView();
        viewer.removeAllModels(); viewer.removeAllShapes(); viewer.removeAllLabels();
        const m = viewer.addModel(xyz, "xyz"), col = colorFn();
        m.setStyle({}, { stick: { radius: 0.13, colorfunc: col }, sphere: { scale: 0.22, colorfunc: col } });
        if (focus >= 0) m.setStyle({ index: focus }, { stick: { radius: 0.13, colorfunc: col }, sphere: { scale: 0.42, colorfunc: col } });
        const c = get("cell");                                      // in-plane cell edges at the sheet height
        if (c.length === 9) {
          let z = 0; for (let i = 0; i < sym.length; i++) z += p[3 * i + 2]; z /= sym.length;
          const A = [c[0], c[1]], B = [c[3], c[4]], P = [[0, 0], A, [A[0] + B[0], A[1] + B[1]], B, [0, 0]];
          for (let k = 0; k < 4; k++)
            viewer.addLine({ start: { x: P[k][0], y: P[k][1], z }, end: { x: P[k + 1][0], y: P[k + 1][1], z }, color: "#9aa5ab", dashed: true });
        }
        for (const [i, j, kind] of get("marks")) {
          const a = { x: p[3 * i], y: p[3 * i + 1], z: p[3 * i + 2] }, b = { x: p[3 * j], y: p[3 * j + 1], z: p[3 * j + 2] };
          viewer.addCylinder({ start: a, end: b, radius: 0.06, dashed: true, color: kind === "extra" ? "#2f9e6a" : "#d0453a" });
        }
        viewer.setHoverable({}, true,
          (a, v) => { if (!a.lab) a.lab = v.addLabel(label(a), { position: { x: a.x, y: a.y, z: a.z }, backgroundColor: "#1c2427",
                                                                 backgroundOpacity: 0.85, fontColor: "white", fontSize: 12 }); },
          (a, v) => { if (a.lab) { v.removeLabel(a.lab); delete a.lab; } });
        viewer.setClickable({}, true, (a) => {
          picked.push(a);
          if (picked.length === 2) {
            const [u, w] = picked, d = Math.hypot(u.x - w.x, u.y - w.y, u.z - w.z);
            info.textContent = `${u.elem}${u.index + 1} – ${w.elem}${w.index + 1}: ${d.toFixed(3)} Å`; picked = [];
          } else info.textContent = `${a.elem}${a.index + 1} picked; click a second atom for the distance`;
        });
        if (keep) viewer.setView(keep);
        else {
          const z = get("zoom_on");
          viewer.zoomTo(z.length ? { within: { distance: 5.5, sel: { index: z } } } : {});
          viewer.rotate(-50, "x"); fresh = false;
        }
        viewer.render();
        frameText(); drawSpark(); drawLegend();
      }
      function frameText() {
        const t = bar.querySelector(".fl"), E = get("energies"), L = get("frame_labels");
        if (!t) return;
        let s = L.length ? L[idx] : `step ${idx + 1} / ${n()}`;
        if (E.length && !L.length) s += ` · ${get("energy_label")} ${sgn(E[idx], 3)}`;
        t.textContent = s;
        const r = bar.querySelector("input.fr"); if (r) r.value = idx;
      }
      function drawSpark() {
        const E = get("energies");
        if (!E.length || n() < 2) { spark.style.display = "none"; return; }
        const W = spark.clientWidth || 600, H = 70, px = 8, py = 12, v = E.filter((x) => x != null);
        let lo = Math.min(...v), hi = Math.max(...v); if (hi - lo < 1e-9) hi = lo + 1;
        const X = (i) => px + (W - 2 * px) * i / (E.length - 1), Y = (e) => H - py - (H - 2 * py) * (e - lo) / (hi - lo);
        let d = "", pen = false;
        E.forEach((e, i) => { if (e == null) { pen = false; return; } d += (pen ? "L" : "M") + X(i).toFixed(1) + " " + Y(e).toFixed(1); pen = true; });
        const dots = E.length <= 20 ? E.map((e, i) => e == null ? `<circle cx="${X(i)}" cy="${H - py}" r="3" fill="none" stroke="#9aa5ab"/>`
          : `<circle cx="${X(i)}" cy="${Y(e)}" r="2.5" fill="#7d8b91"/>`).join("") : "";
        const cur = E[idx] == null ? "" : `<circle cx="${X(idx)}" cy="${Y(E[idx])}" r="5" fill="var(--sac-accent, #2c6bd3)" stroke="white"/>`;
        spark.setAttribute("viewBox", `0 0 ${W} ${H}`);
        spark.innerHTML = `<line x1="${X(idx)}" x2="${X(idx)}" y1="2" y2="${H - 2}" stroke="#c9d2d6"/>
          <path d="${d}" fill="none" stroke="#5d6b70" stroke-width="1.6"/>${dots}${cur}
          <text x="${px}" y="10" font-size="10" fill="#7d8b91">${get("energy_label")}: ${sgn(lo, 2)} … ${sgn(hi, 2)}</text>`;
        spark.onclick = (ev) => { const r = spark.getBoundingClientRect();
          idx = Math.max(0, Math.min(n() - 1, Math.round((ev.clientX - r.left - px) / (r.width - 2 * px) * (n() - 1)))); draw(); };
      }
      function drawLegend() {
        const mm = get("moments");
        let h = get("legend");
        if (colorBy === "moment" && mm.length) {
          const top = Math.max(0.3, ...mm.map(Math.abs));
          h = `atomic moment <span class="m3d-grad"></span> −${top.toFixed(2)} … +${top.toFixed(2)} μB (final geometry) ` + h;
        }
        legend.innerHTML = h;
      }
      function play(btn) {
        if (timer) { clearInterval(timer); timer = null; btn.textContent = "▶ Play"; return; }
        btn.textContent = "❚❚ Pause";
        timer = setInterval(() => { idx = (idx + 1) % n(); draw(); }, 300);
      }
      function animate(btn) {
        if (raf) { cancelAnimationFrame(raf); raf = null; btn.textContent = "▶ Animate"; return; }
        btn.textContent = "❚❚ Pause";
        let t0 = performance.now();
        const step = (t) => { phase += 2 * Math.PI * 0.8 * (t - t0) / 1000; t0 = t; draw(); raf = requestAnimationFrame(step); };
        raf = requestAnimationFrame(step);
      }
      function controls() {
        bar.innerHTML = "";
        const add = (html) => { const d = document.createElement("span"); d.innerHTML = html; bar.append(...d.childNodes); };
        if (n() > 1) {
          add(`<button class="pl">▶ Play</button><input class="fr" type="range" min="0" max="${n() - 1}" step="1" value="${idx}">`);
          bar.querySelector(".pl").onclick = (e) => play(e.currentTarget);
          bar.querySelector(".fr").oninput = (e) => { idx = +e.currentTarget.value; draw(); };
        }
        if (get("mode").length) {
          add(`<button class="an">❚❚ Pause</button><span class="m3d-lbl">amplitude</span>
               <input class="am" type="range" min="0.05" max="0.6" step="0.05" value="${amp}"><span class="m3d-lbl amv">${amp.toFixed(2)} Å</span>`);
          bar.querySelector(".an").onclick = (e) => animate(e.currentTarget);
          bar.querySelector(".am").oninput = (e) => { amp = +e.currentTarget.value; bar.querySelector(".amv").textContent = amp.toFixed(2) + " Å"; };
        }
        if (get("moments").length) {
          add(`<button class="ce on">elements</button><button class="cm">moments</button>`);
          const ce = bar.querySelector(".ce"), cm = bar.querySelector(".cm");
          ce.onclick = () => { colorBy = "element"; ce.classList.add("on"); cm.classList.remove("on"); draw(); };
          cm.onclick = () => { colorBy = "moment"; cm.classList.add("on"); ce.classList.remove("on"); draw(); };
        }
        add(`<button class="rv">reset view</button>`);
        bar.querySelector(".rv").onclick = () => { fresh = true; draw(); };
        if (n() > 1 || get("frame_labels").length) add(`<span class="m3d-lbl fl"></span>`);
      }

      const ro = new ResizeObserver(() => { if (viewer) { viewer.resize(); viewer.render(); drawSpark(); } });
      lib().then(($3D) => {
        viewer = $3D.createViewer(view, { backgroundColor: "white", backgroundAlpha: 0, antialias: true });
        viewer.setHoverDuration(80);
        const f0 = get("frame");
        idx = f0 >= 0 ? Math.min(f0, n() - 1) : n() - 1;
        controls(); draw(); ro.observe(view);
        if (get("mode").length) { raf = null; animate(bar.querySelector(".an")); }
      }).catch((e) => { view.textContent = String(e); });
      return () => { if (timer) clearInterval(timer); if (raf) cancelAnimationFrame(raf); ro.disconnect(); if (viewer) viewer.clear(); };
    }
    export default { render };
    """

    class Mol3D(anywidget.AnyWidget):
        _esm = _ESM
        symbols = traitlets.List([]).tag(sync=True)
        cell = traitlets.List([]).tag(sync=True)              # 9 numbers, cell vectors as rows (Å)
        frames = traitlets.List([]).tag(sync=True)            # flat positions per frame (Å)
        frame = traitlets.Int(-1).tag(sync=True)              # first frame shown; -1 = last
        frame_labels = traitlets.List([]).tag(sync=True)
        energies = traitlets.List([]).tag(sync=True)          # per frame, drawn as a trace under the view
        energy_label = traitlets.Unicode("E (eV)").tag(sync=True)
        moments = traitlets.List([]).tag(sync=True)           # per atom (μB): hover text and "moments" colouring
        colors = traitlets.List([]).tag(sync=True)            # per atom colour; "" = element colour
        atom_labels = traitlets.List([]).tag(sync=True)
        marks = traitlets.List([]).tag(sync=True)             # [i, j, "extra" | "lost"] dashed bonds
        mode = traitlets.List([]).tag(sync=True)              # flat displacement per atom, largest = 1 (Å)
        focus = traitlets.Int(-1).tag(sync=True)              # atom drawn larger (the metal)
        zoom_on = traitlets.List([]).tag(sync=True)           # atoms the camera starts on
        legend = traitlets.Unicode("").tag(sync=True)
        height = traitlets.Int(430).tag(sync=True)

    NONMETAL = {"H", "B", "C", "N", "O", "S", "P", "Si"}

    def mol3d(**kw):
        return mo.ui.anywidget(Mol3D(**kw))

    def metal_of(symbols):
        return next((i for i, s in enumerate(symbols) if s not in NONMETAL), -1)
    return metal_of, mol3d


@app.cell
def _(al, mo, vjson):
    vindex = vjson("index.json")
    sub = mo.ui.radio(["Sites", "Escape paths (S3)", "Vibrational modes (S1)"], value="Sites", inline=True)
    return sub, vindex


@app.cell
def _(al, mo, page, sub, vindex):
    _out = mo.vstack([
        mo.Html(f'<section class="pt-section"><div class="pt-kicker">SACred viewer</div><h2>The DFT structures in 3D'
                f'</h2><p class="pt-lede">{len(vindex["sites"])} relaxed graphene sites (PBE-D3) with ΔG_H, atomic '
                'magnetic moments, relaxation steps and PDOS; the Co escape paths (S3) and vibrational modes (S1) of the '
                'pyrolysis study' + '. Drag to rotate, scroll to '
                'zoom, hover an atom for its label, click two atoms for their distance. Work in progress; values are '
                'preliminary.</p></section>'),
        sub], gap=0.6)
    _out if page.value == "3D viewer" else None
    return


@app.cell
def _(mo, pd, vindex):
    # pyrolysis-study sites first, then by |ΔG_H|
    _rows = pd.DataFrame([{
        "motif": s["motif"], "metal": s["metal"], "ΔG_H (eV)": s["dG_H"], "H state": s["dG_state"],
        "E_f (eV)": s["E_f"], "bare moment (μB)": s["mag_bare"], "pyrolysis study": "yes" if s["stability"] else "",
        "check": "⚠" if (s["note"] or s["note_dG"]) else "", "PDOS": "yes" if s.get("pdos") else ""}
        for s in vindex["sites"]])
    _rows = (_rows.assign(_k=_rows["pyrolysis study"].eq(""), _a=_rows["ΔG_H (eV)"].abs())
             .sort_values(["_k", "_a"]).drop(columns=["_k", "_a"]).reset_index(drop=True))
    site_table = mo.ui.table(_rows, selection="single", page_size=8, show_column_summaries=False,
                             initial_selection=[int(_rows.index[_rows.motif == "Co-N3C:DV"][0])],
                             format_mapping={c: (lambda x: "–" if pd.isna(x) else f"{x:+.2f}")
                                             for c in ("ΔG_H (eV)", "E_f (eV)", "bare moment (μB)")})
    return (site_table,)


@app.cell
def _(mo, site_table, vindex, vjson):
    _by = {s["motif"]: s for s in vindex["sites"]}
    _sel = site_table.value
    site_meta = _by[_sel.iloc[0]["motif"]] if len(_sel) else _by["Co-N3C:DV"]
    site = vjson(f"sites/{site_meta['dir']}.json")
    _states = list(site["states"])
    site_state = mo.ui.dropdown(_states, label="State",
                                value=next((s for s in (site_meta["dG_state"], "bare") if s in _states), _states[0]))
    return site, site_meta, site_state


@app.cell
def _(metal_of, mo, mol3d, np, site, site_meta, site_state):
    _st = site["states"][site_state.value]
    _sym = _st["symbols"]
    _mi = metal_of(_sym)
    _E = _st.get("frame_E") or []
    _marks = (_st.get("note") or {}).get("marks") or []
    _legend = ""
    if any(m["kind"] == "extra" for m in _marks):
        _legend += '<i style="background:#2f9e6a"></i>bond to a non-donor'
    if any(m["kind"] == "lost" for m in _marks):
        _legend += '<i style="background:#d0453a"></i>broken donor bond'
    site_view = mol3d(symbols=_sym, cell=_st["cell"], frames=_st.get("frames") or [_st["pos"]],
                      energies=[e - _E[-1] for e in _E] if len(_E) > 1 else [], energy_label="E − E_final (eV)",
                      moments=_st.get("mag_atoms") or [], marks=[[m["i"], m["j"], m["kind"]] for m in _marks],
                      focus=_mi, zoom_on=[_mi] if _mi >= 0 else [], legend=_legend)

    # donors: atoms within 2.4 Å of the metal, minimum image
    _rows = [("atoms", str(len(_sym))), ("E", f"{_st['E']:.3f} eV"),
             ("total moment", "–" if _st.get("mag") is None else f"{_st['mag']:.2f} μB")]
    if _mi >= 0:
        _P, _C = np.reshape(_st["pos"], (-1, 3)), np.reshape(_st["cell"], (3, 3))
        _f = _P @ np.linalg.inv(_C)
        _d = _f - _f[_mi]
        _r = np.linalg.norm((_d - np.round(_d)) @ _C, axis=1)
        if _st.get("mag_atoms"):
            _rows.append((f"{_sym[_mi]} moment", f"{_st['mag_atoms'][_mi]:+.2f} μB"))
        _rows += [(f"{_sym[_mi]}–{_sym[j]}{j + 1}", f"{_r[j]:.3f} Å") for j in np.argsort(_r) if j != _mi and _r[j] <= 2.4]
    if site_meta["dG_H"] is not None:
        _rows.append((f"ΔG_H ({site_meta['dG_state']})", f"{site_meta['dG_H']:+.3f} eV"))
    if site_meta["E_f"] is not None:
        _rows.append(("E_f", f"{site_meta['E_f']:+.3f} eV"))
    _html = "".join(f"<tr><td>{k}</td><td>{v}</td></tr>" for k, v in _rows)
    _notes = []
    if _st.get("stage"):
        _notes.append(_st["stage"])
    if _st.get("note"):
        _notes.append("⚠ " + _st["note"]["text"])
    _notes.append("Relaxations keep up to 40 steps, evenly spaced; the last one is the final geometry. The moment "
                  "colours use the final geometry.")
    site_info = mo.Html(f'<h3 style="margin:.2rem 0 .4rem">{site_meta["motif"]}</h3><table class="pt-table">{_html}'
                        '</table>' + "".join(f'<p class="pt-note">{t}</p>' for t in _notes))
    return site_info, site_view


@app.cell
def _(mo, page, site_table, sub):
    _out = mo.vstack([
        mo.Html('<p class="pt-note">Pick a site (first the sites of the pyrolysis study, then by |ΔG_H|). ΔG_H in eV '
                '(PBE-D3, with the correction of data/dgh_graphene.csv). ⚠: the metal left the site, partly detached '
                'or bonded to a non-donor atom (materials/graphene/check_sites.py).</p>'),
        site_table], gap=0.3)
    _out if (page.value == "3D viewer" and sub.value == "Sites") else None
    return


@app.cell
def _(mo, page, site_info, site_state, site_view, sub):
    _out = mo.hstack([site_view, mo.vstack([site_state, site_info], gap=0.4)], widths=[3, 2], gap=1.2, align="start")
    _out if (page.value == "3D viewer" and sub.value == "Sites") else None
    return


@app.cell
def _(alt, mo, page, pd, site_meta, sub, vjson):
    # projwfc.x PDOS per spin vs E − E_F (site/viewer/export.py); spin down drawn below zero
    _out = None
    if page.value == "3D viewer" and sub.value == "Sites":
        if site_meta.get("pdos"):
            _p = vjson(f"pdos/{site_meta['dir']}.json")
            _parts, _cap = [], []
            for _k, _d in _p["states"].items():
                _lab = "bare" if _k == "bare" else f"H on {_d['metal']}" if _k == "H_M" else _k
                for _u, _dn, _name in (("d_up", "d_dn", f"{_d['metal']} d"), ("p_up", "p_dn", "donor p"),
                                       ("h_up", "h_dn", "H s")):
                    if _d.get(_u):
                        _parts += [pd.DataFrame({"E": _d["E"], "pdos": _d[_u], "orbital": _name, "spin": "↑ up",
                                                 "state": _lab}),
                                   pd.DataFrame({"E": _d["E"], "pdos": [-v for v in _d[_dn]], "orbital": _name,
                                                 "spin": "↓ down", "state": _lab})]
                _cap.append(f"{_lab}: ε_d {_d['eps_d']:+.2f} eV, m_d {_d['m_d']:.2f} μB")
            _df = pd.concat(_parts)
            _lines = alt.Chart().mark_line(strokeWidth=1.3).encode(
                x=alt.X("E:Q", title="E − E_F (eV)"), y=alt.Y("pdos:Q", title="PDOS (states/eV)"),
                color=alt.Color("orbital:N", title=None, scale=alt.Scale(range=["#3f6fc0", "#c4682f", "#3f9a6a"])),
                strokeDash=alt.StrokeDash("spin:N", title=None, scale=alt.Scale(range=[[1, 0], [4, 3]])))
            _zero = (alt.Chart().transform_aggregate(n="count()", groupby=["state"])   # one E_F line per panel
                     .mark_rule(color="#9aa5ab", strokeDash=[3, 3]).encode(x=alt.datum(0)))
            _chart = (alt.layer(_lines, _zero, data=_df).properties(width=560, height=170)
                      .facet(row=alt.Row("state:N", title=None, sort=["bare"], header=alt.Header(labelAngle=0,
                                                                                         labelAlign="left")))
                      .configure_legend(orient="top"))
            _out = mo.vstack([mo.Html('<h3>Projected DOS</h3>'), _chart, mo.Html(
                f'<p class="pt-note">{"; ".join(_cap)}. Löwdin-projected DOS from projwfc.x, spin up above and spin '
                'down below zero (dashed); donor p summed over the donor atoms. ε_d: d-band centre over −10…5 eV; '
                'm_d: |n↑ − n↓| of the occupied d states (dft/dband.py).</p>')], gap=0.2)
        else:
            _out = mo.Html('<p class="pt-note">No PDOS for this site: projwfc.x was run only for sites with a valid '
                           'ΔG_H on the metal.</p>')
    _out
    return


@app.cell
def _(mo, vindex):
    path_pick = mo.ui.dropdown({p["motif"]: p["dir"] for p in vindex["paths"]}, value=vindex["paths"][0]["motif"],
                               label="Site")
    return (path_pick,)


@app.cell
def _(alt, csv_opt, metal_of, mo, mol3d, path_pick, pd, vjson):
    # S3: IDPP path of the metal out of its site (s = 0) to an adatom on a C6 hollow next to the emptied site (s = 1)
    _p = vjson(f"paths/{path_pick.value}.json")
    _f = _p["frames"]
    _mi = metal_of(_p["symbols"])
    path_view = mol3d(symbols=_p["symbols"], cell=_p["cell"], frames=[f["pos"] for f in _f], frame=0,
                      energies=[f["dE"] if f["converged"] else None for f in _f], energy_label="ΔE (eV)",
                      frame_labels=[f"image {f['image']} · s = {f['s']:.2f} · ΔE "
                                    + (f"{f['dE']:+.2f} eV" if f["converged"] else "no energy (SCF not converged)")
                                    + f" · total moment {f['mag']:+.2f} μB" for f in _f],
                      focus=_mi, zoom_on=[_mi] if _mi >= 0 else [])
    _gate = csv_opt("stability_s3_gate.csv")
    _g = (_gate[_gate.system == _p["motif"]] if _gate is not None else pd.DataFrame())
    _df = pd.DataFrame({"s": [f["s"] for f in _f], "dE": [f["dE"] for f in _f], "image": [f["image"] for f in _f],
                        "converged": ["yes" if f["converged"] else "no" for f in _f]})
    _line = alt.Chart(_df).mark_line(color="#5d6b70", point=alt.OverlayMarkDef(size=60, filled=True)).encode(
        x=alt.X("s:Q", title="path coordinate s"), y=alt.Y("dE:Q", title="ΔE (eV)"),
        tooltip=["image", alt.Tooltip("s:Q", format=".2f"), alt.Tooltip("dE:Q", format="+.2f"), "converged"])
    _rules = alt.Chart(_g).mark_rule(strokeDash=[5, 4], color="#c4682f").encode(y="gate_eV:Q")
    _lab = "gates: " + ", ".join(f"{r.gate_eV:.2f} eV ({r.t_h:g} h, {r.T_C:g} °C)" for r in _g.itertuples())
    _txt = (alt.Chart(pd.DataFrame({"y": [_g.gate_eV.max() if len(_g) else 0], "lab": [_lab]}))
            .mark_text(align="left", dx=4, dy=-7, color="#c4682f", fontSize=11).encode(x=alt.datum(0), y="y:Q",
                                                                                      text="lab:N"))
    path_chart = (_line + _rules + _txt).properties(width="container", height=260)
    _peak = max(f["dE"] for f in _f if f["converged"])
    path_note = mo.Html(
        f'<p class="pt-note">PBE-D3 energy per image along an IDPP path, not a NEB: the highest image is '
        f'{_peak:.2f} eV above the site. Escape within the pyrolysis time needs ΔE below the gate (dashed; '
        'data/stability_s3_gate.csv). The end state alone is above both gates.</p>')
    return path_chart, path_note, path_view


@app.cell
def _(mo, page, path_chart, path_note, path_pick, path_view, sub):
    _out = mo.vstack([path_pick, mo.hstack([path_view, mo.vstack([mo.ui.altair_chart(
        path_chart, chart_selection=False, legend_selection=False), path_note])], widths=[3, 2], gap=1.2,
        align="start")], gap=0.5)
    _out if (page.value == "3D viewer" and sub.value == "Escape paths (S3)") else None
    return


@app.cell
def _(mo, vindex):
    mode_sys = mo.ui.dropdown({m["system"]: m["dir"] for m in vindex["modes"]}, value=vindex["modes"][0]["system"],
                              label="System")
    return (mode_sys,)


@app.cell
def _(mo, mode_sys, vjson):
    mode_data = vjson(f"modes/{mode_sys.value}.json")
    _opts = {f"{k + 1}: {abs(m['nu_cm1']):.1f}{'i' if m['nu_cm1'] < 0 else ''} cm⁻¹": k
             for k, m in enumerate(mode_data["modes"])}
    mode_pick = mo.ui.dropdown(_opts, value=next(iter(_opts)), label="Mode")
    return mode_data, mode_pick


@app.cell
def _(metal_of, mode_data, mode_pick, mol3d, np):
    # S1 partial Hessian: displacement of the idx atoms, scaled so the largest one moves by the amplitude
    _m = mode_data
    _n = len(_m["symbols"])
    _v = np.reshape(_m["modes"][mode_pick.value]["vec"], (-1, 3))
    _v = _v / max(np.linalg.norm(_v, axis=1).max(), 1e-9)
    _full = np.zeros((_n, 3))
    _full[_m["idx"]] = _v
    _mi = metal_of(_m["symbols"])
    mode_view = mol3d(symbols=_m["symbols"], cell=_m["cell"], frames=[_m["pos"]], mode=_full.ravel().round(4).tolist(),
                      colors=["" if i in set(_m["idx"]) else "#c8cdd2" for i in range(_n)], focus=_mi,
                      zoom_on=list(_m["idx"]))
    return (mode_view,)


@app.cell
def _(mo, mode_data, mode_pick, mode_sys, mode_view, page, pd, sub):
    _t = pd.DataFrame({"mode": range(1, len(mode_data["modes"]) + 1),
                       "ν (cm⁻¹)": [f"{abs(m['nu_cm1']):.1f}{'i' if m['nu_cm1'] < 0 else ''}" for m in mode_data["modes"]]})
    _out = mo.hstack([mode_view, mo.vstack([
        mode_sys, mode_pick,
        mo.Html(f'<p class="pt-note">Partial Hessian over {len(mode_data["idx"])} atoms (finite differences, PBE-D3); '
                'the rest of the sheet is greyed out and fixed. Displacements are scaled so the largest atom moves by '
                'the amplitude.</p>'),
        mo.ui.table(_t, selection=None, page_size=15, show_column_summaries=False, show_download=False)], gap=0.4)],
        widths=[3, 2], gap=1.2, align="start")
    _out if (page.value == "3D viewer" and sub.value == "Vibrational modes (S1)") else None
    return


@app.cell
def _():
    al = None
    return (al,)


@app.cell
def _(al, mo, page):
    _out = mo.Html(
        '<section class="pt-section"><div class="pt-kicker">Benchmarks</div><h2>How far can the methods be trusted?'
        '</h2><p class="pt-lede">Two checks, each read from the CSV files in '
        'data/ when the page loads, so they follow the latest runs: the DFT method against experiment (R0)'
        + ' and the survival test on sites whose fate in pyrolysis is known (B)'
        + '. Values are preliminary.</p></section>')
    _out if page.value == "Benchmarks" else None
    return


@app.cell
def _(alt, csv_opt, mo, page, pd):
    _out = None
    if page.value == "Benchmarks":
        # R0 stage 1: signed error of each rung against experiment; colour = |error| / the largest |error| in its row
        _rungs = {"pbe": "PBE", "pbe_d3": "PBE-D3", "u1_d3": "+U 1", "u2_d3": "+U 2", "u3_d3": "+U 3", "u4_d3": "+U 4",
                  "u5_d3": "+U 5"}
        _units = {"A": "Å", "muB": "μB", "deg": "°", "-": ""}
        _b = csv_opt("bench_stage1.csv")
        _b = _b[_b.exp.notna() & _b.rung.isin(list(_rungs))].copy()
        _b["row"] = (_b.quantity + " · " + _b.system.str.replace("_", " ") + _b.unit.map(
            lambda u: f" ({_units.get(u, u)})" if _units.get(u, u) else ""))
        _b["method"] = _b.rung.map(_rungs)
        _b["rel"] = _b.groupby("row")["diff"].transform(                  # 0 = best method of the row, 1 = worst
            lambda d: (d.abs() - d.abs().min()) / (d.abs().max() - d.abs().min()) if d.abs().max() > d.abs().min()
            else 0 * d)
        _b["txt"] = _b["diff"].map(lambda d: f"{d:+.3g}")
        _order = list(dict.fromkeys(_b.row))
        _base = alt.Chart(_b).encode(
            x=alt.X("method:N", sort=list(_rungs.values()), title=None, axis=alt.Axis(orient="top", labelAngle=0)),
            y=alt.Y("row:N", sort=_order, title=None, axis=alt.Axis(labelLimit=400)))
        _heat = _base.mark_rect(stroke="white", strokeWidth=1.5).encode(
            color=alt.Color("rel:Q", legend=None, scale=alt.Scale(range=["#eef4f0", "#e0915e"], domain=[0, 1], interpolate="rgb")),
            tooltip=["row", "method", alt.Tooltip("dft:Q", title="DFT"), alt.Tooltip("exp:Q", title="experiment"),
                     alt.Tooltip("diff:Q", title="DFT − exp"), "note"])
        _txt = _base.mark_text(fontSize=11, font="IBM Plex Mono", color="#1c2427").encode(text="txt:N")
        _r0 = (_heat + _txt).properties(width="container", height=alt.Step(22))

        # thermochemistry (PBE-D3, harmonic): temperature series as small multiples, single values as a table
        _t = csv_opt("bench_thermo_pbe_d3.csv")
        _multi = _t.groupby("quantity").T_K.transform("nunique") > 1
        _ts = _t[_multi].assign(q=lambda d: d.quantity + " (" + d.unit + ")")
        _ts = pd.concat([_ts.assign(source="PBE-D3", value=_ts.dft), _ts.assign(source="experiment", value=_ts.exp)])
        _thermo = alt.Chart(_ts).mark_line(point=True).encode(
            x=alt.X("T_K:Q", title="T (K)"), y=alt.Y("value:Q", title=None, scale=alt.Scale(zero=False)),
            color=alt.Color("source:N", title=None, scale=alt.Scale(range=["#3f6fc0", "#7d8b91"])),
            tooltip=["q", "T_K", alt.Tooltip("value:Q", format=".4g"), "source"],
        ).properties(width=290, height=140).facet(facet=alt.Facet("q:N", title=None), columns=2).resolve_scale(
            y="independent").configure_legend(orient="top")
        _single = (_t[~_multi][["quantity", "T_K", "dft", "exp", "diff", "unit"]]
                   .rename(columns={"T_K": "T (K)", "dft": "PBE-D3", "exp": "experiment", "diff": "PBE-D3 − exp"})
                   .reset_index(drop=True))
        _out = mo.vstack([
            mo.Html('<h3>R0 · the DFT method against experiment</h3><p class="pt-note">Bulk Co, CoO and the gas '
                    'molecules with PBE, PBE-D3 and PBE-D3+U (U = 1–5 eV on Co 3d). Each cell: DFT − experiment in the '
                    'unit of its row; the colour ranks the methods within a row (light = smallest error, all light when the methods agree). PBE-D3 '
                    'without +U is the project method (decided 2026-12-03). data/bench_stage1.csv, '
                    'data/benchmark_exp.csv.</p>'),
            mo.ui.altair_chart(_r0, chart_selection=False, legend_selection=False),
            mo.Html('<h3>R0 · thermochemistry (PBE-D3, harmonic)</h3><p class="pt-note">Co solid (phonons) and the '
                    'gas molecules against JANAF/NIST; data/bench_thermo_pbe_d3.csv.</p>'),
            _thermo,
            mo.ui.table(_single, selection=None, show_column_summaries=False, show_download=False, page_size=12,
                        format_mapping={"PBE-D3": "{:.4g}", "experiment": "{:.4g}", "PBE-D3 − exp": "{:+.3g}"}),
            mo.Html('<p class="pt-note">The HSE06-D3 single points of stage 2 (data/bench_stage2.csv) are not '
                    'usable, so the method stays PBE-D3 (decided 2026-12-03).</p>'),
        ], gap=0.5)
    _out
    return


@app.cell
def _(alt, csv_opt, mo, np, page, pd):
    _out = None
    if page.value == "Benchmarks":
        # B1: formation free energy of N4 sites with a known pyrolysis fate, against the bulk metal or Zn vapour
        _b1 = csv_opt("stability_b1.csv")
        # p_bar is written with 4 decimals (1e-6 bar reads 0.0000): recover p from ΔG_f(p) = ΔG_f(1 bar) − kT ln p
        _kT = 8.617333e-5 * _b1.T_K
        _g1 = _b1[(_b1.sink != "bulk") & (_b1.p_bar == 1)].set_index(["site", "T_K"]).dG_f_eV
        _ref = pd.Series([_g1.get((a, t), np.nan) for a, t in zip(_b1.site, _b1.T_K)], index=_b1.index)
        _b1["p_bar"] = np.where(_b1.sink == "bulk", np.nan, np.exp((_ref - _b1.dG_f_eV) / _kT))
        _b1 = _b1.assign(T_C=(_b1.T_K - 273.15).round(0),
                         site_lab=_b1.site.str.split(":").str[0].str.replace("-", "–") + " (" + _b1.fate_exp + "s)",
                         sink_lab=[("bulk metal" if s == "bulk" else f"{s}, {p:.0e} bar".replace("e+00", "")
                                    .replace("e-0", "e-"))
                                   for s, p in zip(_b1.sink, _b1.p_bar)])
        _sites = list(dict.fromkeys(_b1.site_lab))
        _dg = alt.Chart(_b1).mark_line(point=True).encode(
            x=alt.X("T_C:Q", title="T (°C)", scale=alt.Scale(zero=False)), y=alt.Y("dG_f_eV:Q", title="ΔG_f (eV)"),
            color=alt.Color("site_lab:N", title=None, sort=_sites,
                            scale=alt.Scale(range=["#2f6b4f", "#6fae8c", "#c4682f", "#e3a35c"])),
            strokeDash=alt.StrokeDash("sink_lab:N", title="metal goes to", sort=["bulk metal"],
                                      scale=alt.Scale(range=[[1, 0], [7, 3], [3, 3], [1, 3]]),
                                      legend=alt.Legend(symbolType="stroke", symbolStrokeWidth=2)),
            tooltip=["site_lab", "sink_lab", "T_C", alt.Tooltip("dG_f_eV:Q", format="+.2f")])
        _zero = alt.Chart(pd.DataFrame({"y": [0]})).mark_rule(color="#9aa5ab").encode(y="y:Q")
        _bulk = _b1[_b1.sink == "bulk"]
        _margin = -_bulk.dG_f_eV.max()
        _zn = _b1[(_b1.sink != "bulk") & (_b1.T_C == 1000) & (_b1.p_bar == 1)]
        _pstar = ""
        if len(_zn):                                           # p* where ΔG_f = 0: ln p* = ΔG_f(1 bar) / kT
            _pstar = (f" Zn can leave as vapour only below p_Zn ≈ "
                      f"{np.exp(_zn.dG_f_eV.iloc[0] / (8.617333e-5 * _zn.T_K.iloc[0])):.0e} bar at 1000 °C.")
        # B1 round 2: N loss (S2) from the same sites
        _s2 = csv_opt("stability_b1_s2.csv")
        _s2dg = csv_opt("stability_b1_s2_dg.csv")
        _fate = dict(zip(_b1.site, _b1.fate_exp))
        _min = _s2dg.loc[_s2dg.groupby("system").dG_eV.idxmin()][["system", "dG_eV", "T_C", "route"]]
        _s2 = _s2.merge(_min, on="system").assign(
            fate=lambda d: d.system.map(_fate).fillna("no metal"),
            lab=lambda d: d.system.str.split(":").str[0].str.replace("site_N4_DV", "empty N4").str.replace("-", "–"))
        _bars = alt.Chart(_s2).mark_bar(cornerRadiusEnd=4, height=14).encode(
            y=alt.Y("lab:N", title=None, sort="-x"), x=alt.X("dE_A_eV:Q", title="ΔE of N loss, stage A (eV)"),
            color=alt.Color("fate:N", title="in pyrolysis",
                            scale=alt.Scale(domain=["survive", "fail", "no metal"], range=["#2f6b4f", "#c4682f", "#b5bfc3"])),
            tooltip=["lab", alt.Tooltip("dE_A_eV:Q", format=".2f"), alt.Tooltip("dG_eV:Q", format="+.2f",
                                                                                 title="min ΔG (eV)"), "T_C", "route"])
        _metal = _s2[_s2.fate != "no metal"]
        # B4: carbide and nitride sinks for Co; S3 escape gate
        _b4 = csv_opt("stability_b4_sinks.csv")
        _b4m = (_b4.groupby(["compound", "condition"])[["margin_Co_N2OC_eV", "margin_Co_N3C_eV"]].min().reset_index()
                .rename(columns={"margin_Co_N2OC_eV": "margin Co–N2OC (eV)", "margin_Co_N3C_eV": "margin Co–N3C (eV)"})
                .sort_values("margin Co–N2OC (eV)").reset_index(drop=True))
        _g = csv_opt("stability_s3_gate.csv")
        _out = mo.vstack([
            mo.Html('<h3>B · survival benchmark: N4 sites with a known fate</h3><p class="pt-note">Co–N4 and Fe–N4 '
                    'survive pyrolysis, Zn–N4 and Cu–N4 do not (literature, paper/sac_synthesis_lit.md). The test asks '
                    'whether our stability descriptors separate the two groups.</p>'),
            mo.ui.altair_chart(alt.layer(_dg, _zero, data=_b1).properties(width="container", height=260),
                               chart_selection=False, legend_selection=False),
            mo.Html(f'<p class="pt-note">B1, ΔG_f(T) with μ_M(T) from JANAF and a stand-in ΔF_vib (mean of the two '
                    f'Co sites, ±0.1 eV; data/stability_b1.csv): every site is stable against its bulk metal by at '
                    f'least {_margin:.2f} eV, so ΔG_f alone does not '
                    f'separate survive from fail.{_pstar}</p>'),
            mo.ui.altair_chart(_bars.properties(width="container", height=alt.Step(26)), chart_selection=False,
                               legend_selection=False),
            mo.Html(f'<p class="pt-note">B1 round 2, N loss (S2; data/stability_b1_s2.csv, _dg.csv): the smallest '
                    f'ΔG over 800–1050 °C and the N2 and NH3/H2 routes is {_metal.dG_eV.min():+.2f} eV for the metal '
                    f'sites ({_s2.loc[_s2.fate == "no metal", "dG_eV"].min():+.2f} eV for the empty site), so N loss '
                    'does not catch Cu or Zn either. Odd-electron products: spin still to check.</p>'),
            mo.Html('<h3>Co sinks and escape (the two Co sites of the pyrolysis study)</h3><p class="pt-note">B4: '
                    'no carbide or nitride is a sink for Co; smallest margin '
                    f'{_b4m[["margin Co–N2OC (eV)", "margin Co–N3C (eV)"]].min().min():.2f} eV over 800–1050 °C '
                    '(data/stability_b4_sinks.csv, OQMD formation energies). S3: the metal does not escape within the '
                    'pyrolysis time (data/stability_s3_gate.csv).</p>'),
            mo.ui.table(_b4m.round(2), selection=None, show_column_summaries=False, show_download=False,
                        page_size=8),
            mo.ui.table(_g.rename(columns={"T_C": "T (°C)", "t_h": "time (h)", "dE_min_eV": "ΔE escape (eV)",
                                           "gate_eV": "gate (eV)"}).round(2),
                        selection=None, show_column_summaries=False, show_download=False),
        ], gap=0.5)
    _out
    return


if __name__ == "__main__":
    app.run()
