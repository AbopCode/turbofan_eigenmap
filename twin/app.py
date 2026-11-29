"""Turbofan Virtual Lab: a local web app for experiments on the NASA AGTF30 port (Dash, fully offline).

Run:  ./run.sh app        or        python -m twin.app [--port 8050]

Tabs
  Simulator          recommended experiments: one click on Run gives the full result
  Live engine        the engine running live (Start / Stop, no time limit), every input changeable while it runs,
                     animated cutaway ("engine in action"), gauges, strip charts, linearize-here pole map
  7 experiment tabs  every parameter of each experiment, prefilled with recommended values
  Help

EXTENSION - outside the report objectives O1-O5; the report's numbers come from the eigenmap/ pipeline.
"""
from __future__ import annotations

import argparse
import math
from urllib.parse import parse_qs

import numpy as np
import plotly.graph_objects as go
from dash import (ALL, MATCH, Dash, Input, Output, State, clientside_callback, ctx, dcc, html, no_update)

from eigenmap.engine_model import HEALTH_KEYS

from . import experiments as X
from . import sim

LIVE = sim.LiveSim()
TICK_MS = 120
STRIP = [("speeds", "Shaft speeds", "% of NASA limit", [("Nfan_pct", "fan N1"), ("NHP_pct", "core N3")]),
         ("thrust", "Thrust, fuel", "lbf  |  lbm/s × 10,000", [("Fnet", "net thrust [lbf]"), ("Wf_x", "fuel flow × 10,000")]),
         ("temps", "Temperatures, Ps3", "°R  |  psia × 3", [("T45", "T45 [°R]"), ("T4", "T4 [°R]"), ("Ps3_x", "Ps3 × 3 [psia]")])]
COLORS = X.C
SCENARIOS = {
    "burst": ("Throttle burst: idle → max", [(0.0, {"mode": "auto", "power": 0.0}), (2.0, {"power": 100.0})]),
    "chop": ("Throttle chop: max → idle", [(0.0, {"mode": "auto", "power": 100.0}), (2.0, {"power": 0.0})]),
    "climb": ("Climb to 35,000 ft, Mach 0.8 at max power", [(0.0, {"mode": "auto", "power": 100.0}), (1.0, {"alt": 35000.0, "mach": 0.8})]),
    "descent": ("Descent to sea level at idle", [(0.0, {"mode": "auto", "power": 0.0}), (1.0, {"alt": 0.0, "mach": 0.0})]),
    "wear": ("Engine wears 0 → 5 % (controller compensates)", [(0.0, {"mode": "auto"}), (1.0, {"wear_all": 5.0})]),
    "hot": ("Day gets hotter: ΔT 0 → +27 F", [(1.0, {"dT": 27.0})]),
}


# ------------------------------------------------------------------------------------------------ helpers
def field(label: str, control, unit: str = "", help_: str = ""):
    return html.Div(className="field", children=[html.Label([label, html.Span(" [%s]" % unit if unit else "", className="unit")]), control,
                                                 html.Div(help_, className="help") if help_ else None])


def control_for(eid: str, q: X.P, value=None):
    v = q.default if value is None else value
    pid = {"type": "param", "exp": eid, "name": q.name}
    if q.kind == "num":
        return dcc.Input(id=pid, type="number", value=v, min=q.min, max=q.max, step=q.step if q.step else "any", debounce=True)
    if q.kind == "choice":
        return dcc.Dropdown(id=pid, options=[{"label": l, "value": o} for o, l in q.options], value=v, clearable=False)
    return dcc.Checklist(id=pid, options=[{"label": " " + l, "value": o} for o, l in q.options], value=v,
                         labelStyle={"display": "block", "fontSize": "13px"})


def render_result(r: X.Result, title: str = ""):
    if r.error:
        return html.Div(className="err", children=[html.B("The experiment could not run: "), r.error,
                                                   html.Div("Try values closer to the recommended ones, or press 'Reset to recommended'.")])
    out = []
    if title:
        out.append(html.H3(title))
    if r.tiles:
        out.append(html.Div(className="tiles", children=[html.Div(className="tile", children=[html.Div(k, className="k"), html.Div(v, className="v"),
                                                                                             html.Div(h, className="h")]) for k, v, h in r.tiles]))
    for n in r.notes:
        out.append(html.Div(n, className="note"))
    out.append(html.Div(style={"display": "grid", "gridTemplateColumns": "repeat(auto-fit, minmax(520px, 1fr))", "gap": "10px"},
                        children=[dcc.Graph(figure=f, config={"displaylogo": False, "toImageButtonOptions": {"format": "png", "scale": 3}})
                                  for f in r.figures]))
    if r.table:
        hdr, rows = r.table
        out.append(html.Div(className="table-wrap", children=html.Table(className="res", children=[
            html.Thead(html.Tr([html.Th(h) for h in hdr])), html.Tbody([html.Tr([html.Td(c) for c in row]) for row in rows])])))
    return out


def gauges_html(s: dict):
    lim = s["limits"]
    items = [("Fan speed N1", s["N_fan"], "rpm", lim["N1max"], "%.0f"), ("Core speed N3", s["N_HP"], "rpm", lim["N3max"], "%.0f"),
             ("Net thrust", s["Fnet"], "lbf", 32000, "%.0f"), ("Fuel flow", s["Wf"], "lbm/s", 1.8, "%.3f"),
             ("Burner pressure Ps3", s["Ps3"], "psia", lim["Ps3max"], "%.0f"), ("LPT inlet T45", s["T45"], "°R", lim["T45max"], "%.0f"),
             ("Turbine inlet T4", s["T4"], "°R", 3400, "%.0f"), ("HPC stall margin", s["SM_hpc"], "%", 40, "%.1f"),
             ("Fan speed demand", s["Nc_dem"], "rpm corr.", 2500, "%.0f"), ("TSFC", s["TSFC"], "lbm/h/lbf", 1.0, "%.3f")]
    out = []
    for name, v, unit, mx, fmt in items:
        frac = max(0.0, min(1.0, v / mx)) if mx else 0
        cls = "gauge"
        if name.startswith("HPC stall"):
            cls += " bad" if v < 2 else (" warn" if v < 6 else "")
        elif name in ("Fan speed N1", "Core speed N3", "Burner pressure Ps3", "LPT inlet T45"):
            cls += " bad" if v > mx else (" warn" if v > 0.97 * mx else "")
        out.append(html.Div(className=cls, children=[html.Div(name, className="k"), html.Div([fmt % v, html.Span(" " + unit, className="muted")], className="v"),
                                                     html.Div(className="bar", children=html.Div(className="fill", style={"width": "%.0f%%" % (100 * frac)}))]))
    return out


def strip_fig(key: str, title: str, ytitle: str, traces: list) -> go.Figure:
    f = go.Figure()
    for i, (k, lab) in enumerate(traces):
        f.add_trace(go.Scatter(x=[], y=[], mode="lines", name=lab, line=dict(color=COLORS[i], width=2.2, dash=["solid", "dash", "dot"][i])))
    f.update_layout(title=dict(text=title, font=dict(size=13)), height=260, margin=dict(l=55, r=10, t=32, b=70), template="plotly_white",
                    xaxis=dict(title="time [s]"), yaxis=dict(title=ytitle), legend=dict(orientation="h", y=-0.32, x=0), 
                    uirevision=key)
    return f


def strip_seed(key: str, traces: list):
    """Fill a strip chart with the current history (after Reset or on page load)."""
    h = LIVE.hist
    xs, ys = [], []
    for k, _ in traces:
        xs.append(list(h["t"]))
        ys.append([v * 1e4 for v in h["Wf"]] if k == "Wf_x" else ([v * 3 for v in h["Ps3"]] if k == "Ps3_x" else list(h[k])))
    return xs, ys


def pole_fig(res: dict | None) -> go.Figure:
    f = go.Figure()
    f.update_layout(height=300, template="plotly_white", margin=dict(l=55, r=10, t=36, b=40),
                    title=dict(text="Eigenvalues of A at the current state", font=dict(size=13)),
                    xaxis=dict(title="Re(λ)  [1/s]", range=[-7, 0.5]), yaxis=dict(title="Im(λ)  [1/s]", range=[-1.5, 1.5]))
    if res:
        lam = res["lam"]
        f.add_trace(go.Scatter(x=[z.real for z in lam], y=[z.imag for z in lam], mode="markers", marker=dict(symbol="x", size=16, color=COLORS[0],
                                                                                                         line=dict(width=3)), name="λ"))
        lo = min(z.real for z in lam) * 1.3
        f.update_xaxes(range=[lo, 0.5])
        f.update_yaxes(range=[-1.5, 1.5])
    f.add_vline(x=0, line=dict(color="#c00", width=1.5))
    return f


def settings_from_ui(power, mode, wf, alt, mach, dT, vafn_mode, vafn, vbv_mode, vbv, kp, ki, lims, speed, wear_vals, wear_ids) -> dict:
    health = {i["key"]: float(v or 0.0) for i, v in zip(wear_ids, wear_vals)}
    return {"power": float(power), "mode": mode, "wf_manual": float(wf), "alt": float(alt), "mach": float(mach), "dT": float(dT),
            "vafn_mode": vafn_mode, "vafn": float(vafn), "vbv_mode": vbv_mode, "vbv": float(vbv), "kp_mult": float(kp), "ki_mult": float(ki),
            "limiters": list(lims or []), "speed": float(speed), "health": health}


def slider(id_, mn, mx, step, value, marks=None, tip=True):
    return dcc.Slider(id=id_, min=mn, max=mx, step=step, value=value, marks=marks, updatemode="mouseup",
                      tooltip={"placement": "bottom", "always_visible": False} if tip else None)


# ------------------------------------------------------------------------------------------------ layout
def live_tab():
    s = LIVE.settings
    wear = html.Div(className="wear-grid", children=[
        field(X.COMP_LABEL[k].replace(" capacity", ""), slider({"type": "wear", "key": k}, 0, 8, 0.5, s["health"][k], {0: "0", 4: "4", 8: "8 %"}))
        for k in HEALTH_KEYS])
    controls = html.Div(className="card", children=[
        html.H3("Run"),
        html.Div(className="btn-row", children=[html.Button("▶ Start", id="live-start", className="btn btn-go"),
                                                html.Button("■ Stop", id="live-stop", className="btn btn-stop"),
                                                html.Button("↺ Reset", id="live-reset", className="btn", title="restart from a steady state at the current settings")]),
        field("Simulation speed", slider("live-speed", 0.25, 4, 0.25, 1.0, {0.25: "¼×", 1: "1×", 2: "2×", 4: "4×"}), "", "1× = real time"),
        html.Div(id="live-msg", className="status"),
        html.Div(className="section", children=[html.H4("Throttle and fuel"),
            dcc.RadioItems(id="live-mode", value=s["mode"], options=[{"label": " NASA controller follows the power lever", "value": "auto"},
                                                                    {"label": " Manual fuel (no controller, no protection)", "value": "manual"}],
                           labelStyle={"display": "block"}),
            field("Power lever", slider("live-power", 0, 100, 1, s["power"], {0: "idle", 50: "50", 100: "max"}), "%", "used with the NASA controller"),
            field("Manual fuel flow", slider("live-wf", 0.05, 1.8, 0.005, s["wf_manual"], {0.1: "0.1", 0.9: "0.9", 1.8: "1.8"}), "lbm/s", "used in manual mode"),
            html.Div(className="btn-row", children=[html.Button("fuel −5 %", id="live-fm5", className="btn"), html.Button("fuel +5 %", id="live-fp5", className="btn"),
                                                    html.Span("instant step (switches to manual)", className="muted")])]),
        html.Div(className="section", children=[html.H4("Flight condition"),
            field("Altitude", slider("live-alt", 0, 40000, 500, s["alt"], {0: "0", 20000: "20k", 35000: "35k", 40000: "40k"}), "ft"),
            field("Mach number", slider("live-mach", 0, 0.85, 0.05, s["mach"], {0: "0", 0.4: "0.4", 0.8: "0.8"}), "-"),
            field("Day temperature offset ΔT", slider("live-dT", -40, 50, 1, s["dT"], {-40: "−40", 0: "0", 27: "hot", 50: "+50"}), "F"),
            html.Div("changes are flown smoothly (2,500 ft/s, Mach 0.05/s, 5 F/s)", className="help")]),
        html.Div(className="section", children=[html.H4("Nozzle and bleed valve"),
            dcc.RadioItems(id="live-vafn-mode", value="schedule", inline=True, options=[{"label": " NASA schedule ", "value": "schedule"}, {"label": " manual", "value": "manual"}]),
            field("Bypass nozzle area VAFN", slider("live-vafn", 2400, 8000, 50, s["vafn"], {2400: "2400", 5000: "5000", 8000: "8000"}), "in²"),
            dcc.RadioItems(id="live-vbv-mode", value="schedule", inline=True, options=[{"label": " NASA schedule ", "value": "schedule"}, {"label": " manual", "value": "manual"}]),
            field("Bleed valve VBV", slider("live-vbv", 0, 1, 0.05, s["vbv"], {0: "shut", 0.5: "½", 1: "open"}), "fraction")]),
        html.Div(className="section", children=[html.H4("Engine wear (per component)"), wear]),
        html.Div(className="section", children=[html.H4("Controller"),
            field("Proportional gain ×", slider("live-kp", 0, 5, 0.1, 1.0, {0: "0", 1: "NASA", 5: "5"}), ""),
            field("Integral gain ×", slider("live-ki", 0, 5, 0.1, 1.0, {0: "0", 1: "NASA", 5: "5"}), ""),
            dcc.Checklist(id="live-lims", value=list(sim.LIMITERS), options=[{"label": " " + sim.LIMITER_LABELS[k], "value": k} for k in sim.LIMITERS],
                          labelStyle={"display": "block", "fontSize": "13px"})]),
        html.Div(className="section", children=[html.H4("Scripted scenario"),
            dcc.Dropdown(id="live-scn", value="burst", clearable=False, options=[{"label": v[0], "value": k} for k, v in SCENARIOS.items()]),
            html.Button("▶ Play scenario", id="live-scn-go", className="btn btn-primary", style={"marginTop": "6px"})]),
    ])
    view = html.Div(children=[
        html.Div(className="card", children=[
            html.Div(className="btn-row", style={"justifyContent": "space-between"}, children=[
                html.H3("Engine in action — NASA AGTF30 geared turbofan (Python port)"),
                dcc.Checklist(id="live-labels", value=["on"], options=[{"label": " labels", "value": "on"}])]),
            html.Canvas(id="engine-canvas"),
            html.Div(id="live-gauges", className="gauges")]),
        html.Div(className="card", style={"marginTop": "12px"}, children=[
            html.Div(style={"display": "grid", "gridTemplateColumns": "1fr 1fr 1fr", "gap": "8px"},
                     children=[dcc.Graph(id={"type": "strip", "key": k}, figure=strip_fig(k, t, y, tr), config={"displayModeBar": False})
                               for k, t, y, tr in STRIP])]),
        html.Div(className="card", style={"marginTop": "12px"}, children=[
            html.Div(style={"display": "grid", "gridTemplateColumns": "1fr 1fr", "gap": "12px"}, children=[
                html.Div([html.H3("Linear model here"),
                          html.Div("Freezes the inputs and linearizes the engine at its current state: d(δx)/dt = A δx + B δu. "
                                   "Meaningful when the engine is steady (dN/dt ≈ 0).", className="muted"),
                          html.Div(className="btn-row", style={"marginTop": "6px"}, children=[
                              html.Button("Linearize now", id="live-lin", className="btn btn-primary"),
                              dcc.Checklist(id="live-lin-auto", value=[], options=[{"label": " update every 2 s", "value": "on"}])]),
                          html.Div(id="live-lin-out", style={"marginTop": "8px"})]),
                dcc.Graph(id="live-poles", figure=pole_fig(None), config={"displayModeBar": False})])]),
    ])
    return html.Div(className="page", children=[html.Div(className="live-layout", children=[controls, view]),
                                                dcc.Interval(id="live-tick", interval=TICK_MS, disabled=True),
                                                dcc.Interval(id="live-lin-tick", interval=2000, disabled=True),
                                                dcc.Store(id="live-store"), dcc.Store(id="live-dummy"), dcc.Store(id="live-sync")])


def exp_tab(e: X.Experiment):
    groups = {}
    for q in e.params:
        groups.setdefault(q.group, []).append(q)
    form = [html.H3("Parameters")]
    for g, qs in groups.items():
        form.append(html.H4(g))
        form += [field(q.label, control_for(e.id, q), q.unit, q.help) for q in qs]
    form.append(html.Div(className="btn-row", children=[html.Button("▶ Run", id={"type": "run", "exp": e.id}, className="btn btn-primary"),
                                                        html.Button("Reset to recommended", id={"type": "reset", "exp": e.id}, className="btn")]))
    about = html.Div(className="about", children=[html.B(e.title), html.Div(e.what), html.Div("Course topic: " + e.topic, className="muted"),
                                                  html.Div("What to look for:", style={"marginTop": "6px", "fontWeight": 600}),
                                                  html.Ul([html.Li(t) for t in e.look_for])])
    return html.Div(className="page", children=[html.Div(className="exp-layout", children=[
        html.Div(className="card", children=form),
        html.Div(className="card", children=[about, dcc.Loading(type="circle", children=html.Div(
            id={"type": "result", "exp": e.id}, children=html.Div("Press ▶ Run to start the experiment with these parameters.", className="muted")))])])])


def simulator_tab():
    cards = []
    for pid, eid, title, desc, over in X.PRESETS:
        e = X.BY_ID[eid]
        par = X.preset_params(pid)
        shown = _summary(e, par, over)
        cards.append(html.Div(className="card preset", children=[
            html.Div(e.tab, className="tag"), html.Div(title, className="title"), html.Div(desc, className="muted"),
            html.Div(shown, className="help"),
            html.Div(className="btn-row", children=[html.Button("▶ Run", id={"type": "preset-run", "preset": pid}, className="btn btn-primary"),
                                                    html.Button("Edit in its tab", id={"type": "preset-edit", "preset": pid}, className="btn")])]))
    return html.Div(className="page", children=[
        html.Div(className="card", style={"marginBottom": "12px"}, children=[
            html.H3("Simulator — recommended experiments"),
            html.Div("Each card runs one experiment with recommended parameters. Press ▶ Run and the result appears below. "
                     "To change any parameter, press 'Edit in its tab'. To watch the engine itself running, open the Live engine tab.",
                     className="muted")]),
        html.Div(className="grid-presets", children=cards),
        html.Div(className="card", style={"marginTop": "14px"}, children=[dcc.Loading(type="circle", children=html.Div(
            id="sim-result", children=html.Div("Results appear here.", className="muted")))])])


def _summary(e: X.Experiment, par: dict, over: dict) -> str:
    """Short settings line for a preset card, e.g. '0 ft · M0.00 · +0 F · power 100 % · gains × 0.3'."""
    bits = []
    if "alt" in par:
        bits.append("%s ft · M%.2f · ΔT %+g F" % (format(int(par["alt"]), ","), float(par["mach"]), float(par["dT"])))
    if "power" in par:
        bits.append("power %g %%" % float(par["power"]))
    if float(par.get("health", 0) or 0):
        bits.append("wear %g %%" % float(par["health"]))
    for q in e.params:
        if q.name in over and q.name not in ("alt", "mach", "dT", "power", "health"):
            bits.append("%s %s" % (q.label.lower(), _fmt_val(par[q.name], q.unit)))
    return " · ".join(bits)


def _fmt_val(v, unit):
    if isinstance(v, list):
        return "(%d selected)" % len(v)
    if isinstance(v, float) and (abs(v) < 1e-2 and v != 0):
        return "%g%s" % (v, " " + unit if unit else "")
    return "%s%s" % (v, " " + unit if unit else "")


def help_tab():
    return html.Div(className="page", children=html.Div(className="card helpbox", children=[dcc.Markdown("""
### How to use the lab
* **Simulator**: recommended experiments. Press **▶ Run** on a card; the result appears at the bottom of the page.
* **Live engine**: press **▶ Start**. The engine runs until you press **■ Stop**, with no time limit. Every control works *while it runs*:
  power lever, manual fuel, altitude, Mach, day temperature, nozzle area, bleed valve, wear of each component, controller gains, limiters, speed.
  **↺ Reset** restarts from a steady state at the current settings. **Linearize now** gives the matrix A and its eigenvalues at that moment.
* **Experiment tabs** (Eigenvalue map, Jacobian accuracy, Fragility, Degradation, Gauss–Seidel, Linear vs nonlinear, Throttle transients):
  every parameter of the experiment, prefilled with the recommended values. Change anything and press **▶ Run**.
  **Reset to recommended** restores the defaults. Each chart has a camera button that saves a PNG.

### What the animated engine shows
Air parcels flow through the bypass duct and the core. Each parcel is coloured by its gas temperature, and fewer parcels means less mass flow.
The fan, booster and LP turbine (blue) turn with the LP shaft; the HP compressor and turbine (orange) turn with the core shaft.
Rotation is shown about 30× slower than real so the blades can be seen. The flame grows with fuel flow, and the exhaust plumes lengthen with jet velocity.
The bypass-nozzle lip moves with its area, and the bleed-valve door opens and bleeds core air into the bypass. Worn components turn brown.
Red labels mark a NASA limit that is close or exceeded, or a stall margin below 5 %.

### Honest limits
* The engine is NASA's **conceptual** AGTF30, not a production engine. The drawing is schematic, not an engineering drawing.
* The controller follows NASA's baseline structure with NASA's gains and limits, written in velocity form; it has no sensor or actuator dynamics.
* Below idle, at start-up or far outside NASA's maps the model cannot be solved. The lab then pauses and says so.
* At sea-level idle the model has more than one steady state; the lab uses the one reached from higher power.
* "Max power" away from sea level and 35,000 ft is assumed (corrected fan speed interpolated between NASA's two published points).
""")]))


def build_app() -> Dash:
    app = Dash(__name__, title="Turbofan Virtual Lab", serve_locally=True, suppress_callback_exceptions=True, update_title=None)
    tabs = [dcc.Tab(label="Simulator", value="simulator", children=simulator_tab(), className="lab-tab", selected_className="lab-tab--selected"),
            dcc.Tab(label="Live engine", value="live", children=live_tab(), className="lab-tab", selected_className="lab-tab--selected")]
    tabs += [dcc.Tab(label=e.tab, value=e.id, children=exp_tab(e), className="lab-tab", selected_className="lab-tab--selected") for e in X.EXPERIMENTS]
    tabs.append(dcc.Tab(label="Help", value="help", children=help_tab(), className="lab-tab", selected_className="lab-tab--selected"))
    app.layout = html.Div([
        dcc.Location(id="url"), dcc.Store(id="autorun"),
        html.Div(className="lab-header", children=[html.H1("Turbofan Virtual Lab"),
                                                   html.Span("The Eigenvalue Map of a Turbofan Engine · NASA AGTF30 conceptual geared turbofan, Python port", className="sub")]),
        html.Div(className="tab-row", children=dcc.Tabs(id="tabs", value="simulator", children=tabs, parent_className="tabs")),
    ])
    register_callbacks(app)
    return app


# ------------------------------------------------------------------------------------------------ callbacks
def register_callbacks(app: Dash) -> None:
    # ---- URL: ?tab=live&autostart=1  or  ?preset=burst&autorun=1  (used for screenshots and links)
    @app.callback(Output("tabs", "value"), Output("autorun", "data"), Input("url", "search"))
    def _url(search):
        q = parse_qs((search or "").lstrip("?"))
        tab = q.get("tab", [None])[0]
        auto = None
        if q.get("preset"):
            auto = {"preset": q["preset"][0]}
            tab = tab or "simulator"
        if q.get("autostart"):
            auto = {"autostart": True}
        if q.get("run") and tab in X.BY_ID:
            auto = {"run": tab}
        if q.get("scenario"):
            auto = {"scenario": q["scenario"][0]}
            tab = "live"
        return (tab or "simulator"), auto

    # ---- Simulator: run a preset
    @app.callback(Output("sim-result", "children"), Input({"type": "preset-run", "preset": ALL}, "n_clicks"), Input("autorun", "data"),
                  prevent_initial_call=True)
    def _preset(_clicks, auto):
        trig = ctx.triggered_id
        if isinstance(trig, dict):
            pid = trig["preset"]
        elif auto and auto.get("preset") in X.PRESET_BY_ID:
            pid = auto["preset"]
        else:
            return no_update
        _p, eid, title, desc, _o = X.PRESET_BY_ID[pid]
        r = X.run(eid, X.preset_params(pid))
        return render_result(r, "%s — %s" % (title, desc))

    # ---- Simulator: open a preset in its tab with its parameters
    @app.callback(Output("tabs", "value", allow_duplicate=True), Output({"type": "param", "exp": ALL, "name": ALL}, "value"),
                  Input({"type": "preset-edit", "preset": ALL}, "n_clicks"), prevent_initial_call=True)
    def _edit(clicks):
        trig = ctx.triggered_id
        if not isinstance(trig, dict) or not any(clicks):
            return no_update, [no_update] * len(ctx.outputs_list[1])
        _p, eid, *_ = X.PRESET_BY_ID[trig["preset"]]
        par = X.preset_params(trig["preset"])
        vals = [par[o["id"]["name"]] if o["id"]["exp"] == eid else no_update for o in ctx.outputs_list[1]]
        return eid, vals

    # ---- experiment tabs
    @app.callback(Output({"type": "result", "exp": MATCH}, "children"), Input({"type": "run", "exp": MATCH}, "n_clicks"), Input("autorun", "data"),
                  State({"type": "param", "exp": MATCH, "name": ALL}, "value"), prevent_initial_call=True)
    def _run(_n, auto, values):
        ids = [s["id"] for s in ctx.states_list[0]]
        eid = ids[0]["exp"]
        if ctx.triggered_id == "autorun" and not (auto and auto.get("run") == eid):
            return no_update
        params = {i["name"]: v for i, v in zip(ids, values)}
        for q in X.BY_ID[eid].params:          # empty number boxes fall back to the recommended value
            if params.get(q.name) is None:
                params[q.name] = q.default
        return render_result(X.run(eid, params))

    @app.callback(Output({"type": "param", "exp": MATCH, "name": ALL}, "value", allow_duplicate=True),
                  Input({"type": "reset", "exp": MATCH}, "n_clicks"), prevent_initial_call=True)
    def _reset(_n):
        ids = [o["id"] for o in ctx.outputs_list]
        d = X.defaults(ids[0]["exp"])
        return [d[i["name"]] for i in ids]

    # ---- live engine: settings
    live_inputs = [Input("live-power", "value"), Input("live-mode", "value"), Input("live-wf", "value"), Input("live-alt", "value"),
                   Input("live-mach", "value"), Input("live-dT", "value"), Input("live-vafn-mode", "value"), Input("live-vafn", "value"),
                   Input("live-vbv-mode", "value"), Input("live-vbv", "value"), Input("live-kp", "value"), Input("live-ki", "value"),
                   Input("live-lims", "value"), Input("live-speed", "value"), Input({"type": "wear", "key": ALL}, "value")]

    @app.callback(Output("live-msg", "children"), Output("live-store", "data", allow_duplicate=True), *live_inputs,
                  State({"type": "wear", "key": ALL}, "id"), prevent_initial_call="initial_duplicate")
    def _settings(power, mode, wf, alt, mach, dT, vm, vafn, bm, vbv, kp, ki, lims, speed, wear, wear_ids):
        msg = LIVE.update(settings_from_ui(power, mode, wf, alt, mach, dT, vm, vafn, bm, vbv, kp, ki, lims, speed, wear, wear_ids))
        snap = LIVE.snapshot()
        return (msg or ("Running." if snap["running"] else "Stopped. Press ▶ Start.")), snap

    # ---- live engine: start / stop / reset / scenario / fuel pulses
    @app.callback(Output("live-tick", "disabled"), Output("live-store", "data", allow_duplicate=True),
                  Output({"type": "strip", "key": ALL}, "figure"), Output("live-msg", "children", allow_duplicate=True),
                  Input("live-start", "n_clicks"), Input("live-stop", "n_clicks"), Input("live-reset", "n_clicks"),
                  Input("live-scn-go", "n_clicks"), Input("live-fm5", "n_clicks"), Input("live-fp5", "n_clicks"), Input("autorun", "data"),
                  State("live-scn", "value"), prevent_initial_call=True)
    def _runctl(_a, _b, _c, _d, _e, _f, auto, scn):
        trig = ctx.triggered_id
        figs = [no_update] * len(STRIP)
        msg = no_update
        if trig == "autorun":
            if auto and auto.get("scenario") in SCENARIOS:
                trig, scn = "live-scn-go", auto["scenario"]
            elif auto and auto.get("autostart"):
                trig = "live-start"
            else:
                return no_update, no_update, figs, no_update
        if trig == "live-start":
            LIVE.running, LIVE.message, LIVE.last_wall = True, "", None
            msg = "Running."
        elif trig == "live-stop":
            LIVE.running = False
            msg = "Stopped at t = %.1f s. Press ▶ Start to continue." % LIVE.t
        elif trig == "live-reset":
            msg = LIVE.reset()
            figs = []
            for k, t, y, tr in STRIP:
                f = strip_fig(k, t, y, tr)
                xs, ys = strip_seed(k, tr)
                for i in range(len(tr)):
                    f.data[i].x, f.data[i].y = xs[i], ys[i]
                figs.append(f)
        elif trig == "live-scn-go":
            label, events = SCENARIOS[scn]
            first = dict(events[0][1]) if events[0][0] == 0.0 else {}
            if first:
                LIVE.update(_expand(first))
                msg = LIVE.reset()
            LIVE.scenario = [(LIVE.t + t, _expand(ev)) for t, ev in events if t > 0.0 or not first]
            LIVE.scenario_label = label
            LIVE.running, LIVE.last_wall = True, None
            msg = "Scenario: %s" % label
            figs = [strip_fig(k, t, y, tr) for k, t, y, tr in STRIP]
        elif trig in ("live-fm5", "live-fp5"):
            LIVE.fuel_pulse(-5.0 if trig == "live-fm5" else 5.0)
            msg = "Fuel step %s5 %% (manual mode)." % ("−" if trig == "live-fm5" else "+")
        return (not LIVE.running), LIVE.snapshot(), figs, msg

    # ---- live engine: the clock
    @app.callback(Output("live-store", "data"), Output({"type": "strip", "key": ALL}, "extendData"), Output("live-gauges", "children"),
                  Output("live-msg", "children", allow_duplicate=True), Output("live-sync", "data"), Output("live-tick", "disabled", allow_duplicate=True),
                  Input("live-tick", "n_intervals"), prevent_initial_call=True)
    def _tick(_n):
        rows = LIVE.tick()
        sync = no_update
        sc = getattr(LIVE, "scenario", None)
        if sc:
            due = [ev for t, ev in sc if t <= LIVE.t]
            if due:
                for ev in due:
                    LIVE.update(ev)
                LIVE.scenario = [(t, ev) for t, ev in sc if t > LIVE.t]
                sync = dict(LIVE.settings, health=dict(LIVE.settings["health"]))
        snap = LIVE.snapshot()
        ext = []
        for k, _t, _y, tr in STRIP:
            if not rows:
                ext.append(no_update)
                continue
            sub = rows[:: max(1, len(rows) // 4)]
            xs = [[r["t"] for r in sub] for _ in tr]
            ys = [[(r["Wf"] * 1e4 if key == "Wf_x" else (r["Ps3"] * 3 if key == "Ps3_x" else r[key])) for r in sub] for key, _ in tr]
            ext.append((dict(x=xs, y=ys), list(range(len(tr))), int(sim.LiveSim.WINDOW / (TICK_MS / 1000.0)) * 4))
        msg = snap["message"] if snap["message"] else no_update
        stop = (not snap["running"]) if snap["message"] else no_update
        return snap, ext, gauges_html(snap), msg, sync, stop

    # ---- scenario events move the UI controls too
    @app.callback(Output("live-power", "value"), Output("live-alt", "value"), Output("live-mach", "value"), Output("live-dT", "value"),
                  Output("live-mode", "value"), Output({"type": "wear", "key": ALL}, "value"), Input("live-sync", "data"), prevent_initial_call=True)
    def _sync(s):
        if not s:
            return (no_update,) * 5 + ([no_update] * len(HEALTH_KEYS),)
        return s["power"], s["alt"], s["mach"], s["dT"], s["mode"], [s["health"][k] for k in HEALTH_KEYS]

    # ---- gauges also when paused (after reset / settings)
    @app.callback(Output("live-gauges", "children", allow_duplicate=True), Input("live-store", "data"), prevent_initial_call="initial_duplicate")
    def _g(snap):
        return gauges_html(snap or LIVE.snapshot())

    # ---- push data to the animated engine (runs in the browser)
    clientside_callback("function(d, lab){ if (window.LabEngine) { window.LabEngine.update(d); window.LabEngine.setLabels((lab||[]).length>0); } return null; }",
                        Output("live-dummy", "data"), Input("live-store", "data"), Input("live-labels", "value"))

    # ---- linearize here
    @app.callback(Output("live-lin-tick", "disabled"), Input("live-lin-auto", "value"))
    def _linauto(v):
        return not ("on" in (v or []))

    @app.callback(Output("live-lin-out", "children"), Output("live-poles", "figure"), Input("live-lin", "n_clicks"), Input("live-lin-tick", "n_intervals"),
                  prevent_initial_call=True)
    def _lin(_n, _m):
        try:
            res = LIVE.linearize_here()
        except Exception as exc:  # noqa: BLE001
            return html.Div("Could not linearize here: %s" % exc, className="err"), no_update
        A, B = res["A"], res["B"]
        steady = res["dNdt_rel"] < 1e-3
        body = [html.Div(className="tiles", children=[
            html.Div(className="tile", children=[html.Div("λ₁, λ₂ [1/s]", className="k"), html.Div(", ".join(X._fmt_lam(z) for z in res["lam"]), className="v")]),
            html.Div(className="tile", children=[html.Div("τ slow / τ fast", className="k"), html.Div("%.2f / %.2f s" % (res["tau_slow"], res["tau_fast"]), className="v")]),
            html.Div(className="tile", children=[html.Div("κ(V)", className="k"), html.Div("%.2f" % res["kappaV"], className="v")]),
            html.Div(className="tile", children=[html.Div("stable?", className="k"), html.Div("yes" if res["stable"] else "NO", className="v")])]),
            dcc.Markdown("A = [[%.4g, %.4g], [%.4g, %.4g]] 1/s,  B = [%.4g, %.4g] rpm/s per lbm/s  (at t = %.1f s)" % (*A.ravel(), *B, res["t"]))]
        if not steady:
            body.append(html.Div("The engine is not in steady state here (|dN/dt|/N = %.1e 1/s): wait until it settles for a true linearization."
                                 % res["dNdt_rel"], className="note"))
        return body, pole_fig(res)


def _expand(ev: dict) -> dict:
    ev = dict(ev)
    if "wear_all" in ev:
        lv = ev.pop("wear_all")
        ev["health"] = {k: float(lv) for k in HEALTH_KEYS}
    return ev


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8050)
    ap.add_argument("--host", default="127.0.0.1")
    a = ap.parse_args()
    build_app().run(host=a.host, port=a.port, debug=False)


if __name__ == "__main__":
    main()
