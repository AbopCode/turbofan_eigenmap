"""Experiment registry of the virtual lab: every experiment's parameters (with recommended values, ranges, units and help
text) and its run function. The app builds its forms and the Simulator presets from this file.

Each run function takes a dict of parameter values and returns a Result: figures, number tiles, a table and notes.
All numbers come from the same engine model and the same own math routines as the report study (eigenmap/).
Course topic: see each experiment's `topic`.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from types import SimpleNamespace

import numpy as np
import plotly.graph_objects as go
from scipy.integrate import solve_ivp

from eigenmap import mathcore as mc
from eigenmap.engine_model import Controls, Env, HEALTH_KEYS, load_engine
from eigenmap.layer2_fd import eig_error
from eigenmap.layer3_bauerfike import monte_carlo
from eigenmap.layer4_degradation import sweep as deg_sweep
from eigenmap.linearize import fd_AB, normalized_A, reference_AB

from . import sim

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948", "#52514e", "#0b0b0b", "#9a6a00"]
DASH = ["solid", "dash", "dot", "dashdot", "longdash", "longdashdot", "solid", "dash", "dot", "dashdot", "longdash"]
SYM = ["circle", "square", "triangle-up", "diamond", "triangle-down", "cross", "x", "star", "hexagon", "pentagon", "circle-open"]
COMP_LABEL = {"fan_eff": "fan efficiency", "fan_flow": "fan flow capacity", "lpc_eff": "booster (LPC) efficiency",
              "lpc_flow": "booster (LPC) flow capacity", "hpc_eff": "HPC efficiency", "hpc_flow": "HPC flow capacity",
              "hpt_eff": "HPT efficiency", "hpt_flow": "HPT flow capacity", "lpt_eff": "LPT efficiency",
              "lpt_flow": "LPT flow capacity", "combined": "all ten together"}


# ------------------------------------------------------------------------------------------------ parameter spec
@dataclass
class P:
    name: str
    label: str
    kind: str                      # "num" | "choice" | "multi"
    default: object
    unit: str = ""
    help: str = ""
    min: float | None = None
    max: float | None = None
    step: float | None = None
    options: list = field(default_factory=list)    # [(value, label)]
    group: str = "Settings"


def point_params(alt=0.0, mach=0.0, dT=0.0, power=100.0, health=0.0, group="Operating point") -> list:
    return [
        P("alt", "Altitude", "num", alt, "ft", "0 = sea level; cruise is 35,000 ft.", 0, 40000, 500, group=group),
        P("mach", "Flight Mach number", "num", mach, "-", "0 = standing still; cruise is 0.8.", 0, 0.85, 0.05, group=group),
        P("dT", "Day temperature offset", "num", dT, "F", "+27 F is NASA's hot day.", -40, 50, 1, group=group),
        P("power", "Power setting", "num", power, "%", "0 = idle (NASA's minimum burner pressure), 100 = max power.", 0, 100, 5, group=group),
        P("health", "Engine wear (all components)", "num", health, "%", "Reduces efficiency and flow capacity of fan, LPC, HPC, HPT, LPT together.",
          0, 8, 0.5, group=group),
    ]


@dataclass
class Result:
    figures: list = field(default_factory=list)
    tiles: list = field(default_factory=list)       # (label, value text, hint)
    table: tuple | None = None                      # (header, rows)
    notes: list = field(default_factory=list)
    error: str = ""


@dataclass
class Experiment:
    id: str
    title: str
    tab: str
    topic: str
    what: str
    look_for: list
    params: list
    run: object


def _env(p: dict) -> Env:
    return Env(float(p["alt"]), float(p["mach"]), float(p["dT"]))


def _theta(p: dict) -> dict:
    return sim.health_dict(float(p.get("health", 0.0)))


def _fig(title: str, xt: str, yt: str, h: int = 360) -> go.Figure:
    f = go.Figure()
    f.update_layout(title=dict(text=title, font=dict(size=14)), xaxis_title=xt, yaxis_title=yt, height=h,
                    template="plotly_white", margin=dict(l=60, r=20, t=50, b=50), legend=dict(font=dict(size=11)))
    return f


def _fmt_lam(z: complex) -> str:
    return "%.3f" % z.real if abs(z.imag) < 1e-12 else "%.3f %s %.3fi" % (z.real, "+" if z.imag >= 0 else "-", abs(z.imag))


def _point(p: dict) -> sim.Trim:
    return sim.trim_at(_env(p), float(p["power"]) / 100.0, _theta(p))


# ------------------------------------------------------------------------------------------------ 1. eigenvalue map
def run_eigmap(p: dict) -> Result:
    env, theta = _env(p), _theta(p)
    n = int(p["n_points"])
    pw = np.linspace(float(p["p_min"]), float(p["p_max"]), n) / 100.0
    rows, pts = [], []
    for w in pw[::-1]:
        tr = sim.trim_at(env, float(w), theta)
        e = sim.eig_info(tr.A, tr.sp.x0)
        pts.append((w, tr, e))
    pts = pts[::-1]
    r = Result()
    f1 = _fig("Eigenvalues of A in the complex plane (colour = power)", "Re(λ)  [1/s]", "Im(λ)  [1/s]", 420)
    for mode, sym in ((0, "circle"), (1, "diamond")):
        lams = [sorted(e["lam"], key=lambda z: (abs(z.real), -z.imag))[mode] for _, _, e in pts]
        f1.add_trace(go.Scatter(x=[z.real for z in lams], y=[z.imag for z in lams], mode="markers+lines", name=["slow mode", "fast mode"][mode],
                                marker=dict(symbol=sym, size=11, color=[100 * w for w, _, _ in pts], colorscale="Blues", cmin=-20, cmax=100,
                                            line=dict(width=1, color="#333"), showscale=(mode == 0), colorbar=dict(title="power %")),
                                line=dict(color="#999", width=1, dash=["solid", "dot"][mode]),
                                text=["%.0f %% power" % (100 * w) for w, _, _ in pts], hovertemplate="%{text}<br>λ = %{x:.3f} %{y:+.3f}i<extra></extra>"))
    f1.add_vline(x=0, line=dict(color="#c00", width=1.5), annotation_text="stability boundary", annotation_position="top")
    f2 = _fig("Time constants τ = -1/Re(λ)", "power  [%]", "τ  [s]")
    f2.add_trace(go.Scatter(x=100 * pw, y=[e["tau_slow"] for _, _, e in pts], name="τ slow", mode="lines+markers", line=dict(color=C[0])))
    f2.add_trace(go.Scatter(x=100 * pw, y=[e["tau_fast"] for _, _, e in pts], name="τ fast", mode="lines+markers",
                            line=dict(color=C[1], dash="dash"), marker=dict(symbol="square")))
    f3 = _fig("Eigenvector condition number κ(V)", "power  [%]", "κ(V)  [-]")
    key = "kappaV" if p["form"] == "normalized" else "kappaV_raw"
    kap = []
    for _, tr, e in pts:
        if key == "kappaV":
            kap.append(e["kappaV"])
        else:
            lam, _ = mc.eig2x2(tr.A)
            kap.append(mc.kappa2(mc.eigvec2x2(tr.A, lam)))
    f3.add_trace(go.Scatter(x=100 * pw, y=kap, mode="lines+markers", name="κ(V), %s states" % p["form"], line=dict(color=C[2])))
    f4 = _fig("Stability test for 2x2: tr(A) < 0 and det(A) > 0", "power  [%]", "value")
    f4.add_trace(go.Scatter(x=100 * pw, y=[e["tr"] for _, _, e in pts], name="tr(A)  [1/s]", line=dict(color=C[0])))
    f4.add_trace(go.Scatter(x=100 * pw, y=[e["det"] for _, _, e in pts], name="det(A)  [1/s²]", line=dict(color=C[1], dash="dash")))
    f4.add_trace(go.Scatter(x=100 * pw, y=[e["disc"] for _, _, e in pts], name="discriminant tr²-4det", line=dict(color=C[3], dash="dot")))
    f4.add_hline(y=0, line=dict(color="#999"))
    r.figures = [f1, f2, f3, f4]
    ts = [e["tau_slow"] for _, _, e in pts]
    r.tiles = [("τ slow at lowest power", "%.2f s" % ts[0], ""), ("τ slow at highest power", "%.2f s" % ts[-1], ""),
               ("ratio low/high", "%.1f x" % (ts[0] / ts[-1]), "> 1 means slower at low power"),
               ("all stable?", "yes" if all(e["stable"] for _, _, e in pts) else "NO", "every Re(λ) < 0"),
               ("largest κ(V)", "%.2f" % max(kap), p["form"] + " states")]
    hdr = ["power %", "Fnet lbf", "W_f lbm/s", "N_LP rpm", "N_HP rpm", "a11", "a12", "a21", "a22", "λ1", "λ2", "τ slow s", "τ fast s", "κ(V)"]
    r.table = (hdr, [["%.0f" % (100 * w), "%.0f" % tr.sp.out["Fnet"], "%.4f" % tr.sp.ctrl.Wf, "%.0f" % tr.sp.x0[0], "%.0f" % tr.sp.x0[1]]
                     + ["%.4g" % v for v in tr.A.ravel()] + [_fmt_lam(e["lam"][0]), _fmt_lam(e["lam"][1]), "%.3f" % e["tau_slow"],
                                                             "%.3f" % e["tau_fast"], "%.2f" % k] for (w, tr, e), k in zip(pts, kap)])
    if any(e["disc"] < 0 for _, _, e in pts):
        r.notes.append("Some points have a complex eigenvalue pair (discriminant < 0): the two spools exchange energy and the response "
                       "has a small oscillation. Both modes then share the same τ.")
    return r


# ------------------------------------------------------------------------------------------------ 2. Jacobian accuracy
def run_fd(p: dict) -> Result:
    tr = _point(p)
    eng = load_engine()
    ref = reference_AB(eng, tr.sp, tol=1e-13, jac=tr.jac)
    lam_ref, _ = mc.eig2x2(ref["A"])
    e0, e1 = int(p["h_min_exp"]), int(p["h_max_exp"])
    per = int(p["per_decade"])
    hs = [10.0 ** (e0 + k / per) for k in range((e1 - e0) * per + 1)]
    tols = sorted(float(t) for t in (p["tols"] or ["1e-6"]))
    schemes = ["forward", "central"] if p["scheme"] == "both" else [p["scheme"]]
    sp = tr.sp
    if p["start"] == "offset":
        off = float(p["offset_pct"]) / 100.0
        sp = SimpleNamespace(**{**vars(tr.sp), "z0": np.asarray(tr.sp.z0) * (1 + off * np.array([1, -1, 1, -1, 1, -1, 1.0]))})
    r = Result()
    f = _fig("Eigenvalue error of the finite-difference Jacobian vs step h", "relative step h  [-]", "max |λ_FD − λ_ref| / |λ_ref|", 460)
    f.update_xaxes(type="log", exponentformat="power")
    f.update_yaxes(type="log", exponentformat="power")
    best = []
    i = 0
    for scheme in schemes:
        for tol in tols:
            err = []
            for h in hs:
                try:
                    A, _ = fd_AB(eng, sp, h, scheme, tol, tr.jac, "converged")
                    err.append(eig_error(A, lam_ref))
                except Exception:
                    err.append(float("nan"))
            e = np.array(err, float)
            k = int(np.nanargmin(e))
            best.append((scheme, tol, hs[k], e[k]))
            f.add_trace(go.Scatter(x=hs, y=e, mode="lines+markers", name="%s, tol %g" % (scheme, tol),
                                   line=dict(color=C[i % 11], dash="solid" if scheme == "forward" else "dash"),
                                   marker=dict(symbol=SYM[i % 11], size=6)))
            i += 1
    f2 = _fig("Best step h vs solver tolerance (dotted lines: slope 1/2 = textbook noise law, slope 1)", "solver tolerance tol", "best h", 380)
    f2.update_xaxes(type="log", exponentformat="power")
    f2.update_yaxes(type="log", exponentformat="power")
    for j, scheme in enumerate(schemes):
        b = [(t, h) for s, t, h, _ in best if s == scheme]
        f2.add_trace(go.Scatter(x=[t for t, _ in b], y=[h for _, h in b], mode="lines+markers", name=scheme,
                                line=dict(color=C[j], dash=["solid", "dash"][j]), marker=dict(size=10, symbol=SYM[j])))
    if len(tols) > 1:
        t0, h0 = tols[0], [h for s, t, h, _ in best if s == schemes[0]][0]
        for slope in (0.5, 1.0):
            f2.add_trace(go.Scatter(x=[tols[0], tols[-1]], y=[h0, h0 * (tols[-1] / t0) ** slope], mode="lines", showlegend=False,
                                    line=dict(color="#aaa", dash="dot")))
    r.figures = [f, f2]
    r.tiles = [("reference eigenvalues", ", ".join(_fmt_lam(z) for z in lam_ref), "central + Richardson, tol 1e-13")]
    for s, t, h, e in best[:6]:
        r.tiles.append(("best h (%s, tol %g)" % (s, t), "%.1e" % h, "error %.1e" % e))
    r.table = (["scheme", "tol", "best h", "smallest error"], [[s, "%g" % t, "%.2e" % h, "%.2e" % e] for s, t, h, e in best])
    r.notes = ["Left side of each curve: too small a step, the solver's leftover error (or round-off) is divided by h. "
               "With the 'converged' start a tiny step can need ZERO solver iterations, giving a flat plateau of wrong slopes.",
               "Right side: too large a step, the Taylor truncation error (∝ h forward, ∝ h² central)."]
    return r


# ------------------------------------------------------------------------------------------------ 3. fragility
def run_fragility(p: dict) -> Result:
    tr = _point(p)
    A = tr.A if p["form"] == "rpm" else normalized_A(tr.A, tr.sp.x0)
    n, norm, seed = int(p["n_samples"]), float(p["E_norm"]), int(p["seed"])
    m = monte_carlo(A, n, norm, seed)
    lam, _ = mc.eig2x2(A)
    rng = np.random.default_rng(seed)
    Es = mc.random_perturbations(rng, min(n, 3000), norm)
    cloud = np.linalg.eigvals(A[None] + Es).ravel()
    r = Result()
    from plotly.subplots import make_subplots
    f = make_subplots(rows=1, cols=2, subplot_titles=["zoom on λ₁ = %s" % _fmt_lam(lam[0]), "zoom on λ₂ = %s" % _fmt_lam(lam[1])])
    th = np.linspace(0, 2 * np.pi, 120)
    for k, z in enumerate(lam):
        near = cloud[np.abs(cloud - z) <= np.min(np.abs(cloud[:, None] - np.array(lam)[None, :]), axis=1) + 1e-15]
        f.add_trace(go.Scattergl(x=near.real, y=near.imag, mode="markers", name="eigenvalues of A + E", showlegend=(k == 0),
                                 marker=dict(size=3, color=C[0], opacity=0.4)), row=1, col=k + 1)
        f.add_trace(go.Scatter(x=[z.real], y=[z.imag], mode="markers", name="eigenvalue of A", showlegend=(k == 0),
                               marker=dict(size=13, symbol="x", color="#000", line=dict(width=2))), row=1, col=k + 1)
        f.add_trace(go.Scatter(x=z.real + m["bound"] * np.cos(th), y=z.imag + m["bound"] * np.sin(th), mode="lines", showlegend=(k == 0),
                               name="Bauer–Fike bound κ(V)·||E||", line=dict(color=C[1], dash="dash")), row=1, col=k + 1)
        w = 1.25 * m["bound"]
        f.update_xaxes(range=[z.real - w, z.real + w], title_text="Re  [1/s]", row=1, col=k + 1)
        f.update_yaxes(range=[z.imag - w, z.imag + w], title_text="Im  [1/s]", scaleanchor="x%s" % ("" if k == 0 else "2"), row=1, col=k + 1)
    f.update_layout(title=dict(text="Eigenvalues of A + E for %d random E (||E||₂ = %g): all inside the circles" % (len(Es), norm), font=dict(size=14)),
                    height=430, template="plotly_white", margin=dict(l=60, r=20, t=70, b=50), legend=dict(orientation="h", y=-0.2))
    sh = mc.eig_shift_batch(A, mc.random_perturbations(np.random.default_rng(seed), n, norm))
    f2 = _fig("How far the eigenvalues moved, as a fraction of the Bauer–Fike bound", "shift / bound  [-]", "count", 340)
    f2.add_trace(go.Histogram(x=sh / m["bound"], nbinsx=60, marker=dict(color=C[2]), name="shift / bound"))
    f2.add_vline(x=1.0, line=dict(color=C[1], dash="dash"), annotation_text="bound")
    r.figures = [f, f2]
    if p["across_power"] == "yes":
        pw = np.linspace(0, 1, int(p["n_points"]))
        rows = []
        for w in pw:
            t2 = sim.trim_at(_env(p), float(w), _theta(p))
            A2 = t2.A if p["form"] == "rpm" else normalized_A(t2.A, t2.sp.x0)
            m2 = monte_carlo(A2, min(n, 5000), norm, seed)
            rows.append((w, m2, sim.eig_info(t2.A, t2.sp.x0)["tau_slow"]))
        f3 = _fig("Fragility across power (same ||E||₂)", "power  [%]", "eigenvalue shift  [1/s]")
        f3.add_trace(go.Scatter(x=100 * pw, y=[m2["worst"] for _, m2, _ in rows], name="worst shift", mode="lines+markers", line=dict(color=C[0])))
        f3.add_trace(go.Scatter(x=100 * pw, y=[m2["bound"] for _, m2, _ in rows], name="Bauer–Fike bound", mode="lines+markers",
                                line=dict(color=C[1], dash="dash"), marker=dict(symbol="square")))
        f4 = _fig("Slow time constant across power", "power  [%]", "τ slow  [s]")
        f4.add_trace(go.Scatter(x=100 * pw, y=[t for _, _, t in rows], mode="lines+markers", line=dict(color=C[2]), name="τ slow"))
        r.figures += [f3, f4]
        slowest = max(rows, key=lambda q: q[2])
        frag = max(rows, key=lambda q: q[1]["worst"])
        r.notes.append("Slowest power setting here: %.0f %%; most fragile: %.0f %% (%s)." % (
            100 * slowest[0], 100 * frag[0], "the same point" if slowest[0] == frag[0] else "different points"))
    r.tiles = [("κ(V)", "%.2f" % (m["bound"] / norm), p["form"] + " states"), ("Bauer–Fike bound", "%.2e" % m["bound"], "κ(V)·||E||₂ [1/s]"),
               ("worst shift", "%.2e" % m["worst"], "max over %d samples" % n), ("median shift", "%.2e" % m["median"], ""),
               ("worst / bound", "%.2f" % m["worst_over_bound"], "never above 1 (theorem)"),
               ("pairs that flip real↔complex", "%.1f %%" % (100 * m["flip_fraction"]), "")]
    return r


# ------------------------------------------------------------------------------------------------ 4. degradation
def run_degradation(p: dict) -> Result:
    tr = _point(dict(p, health=0.0))
    eng = load_engine()
    levels = list(np.linspace(0, float(p["max_level"]) / 100.0, int(p["n_levels"])))
    rules = ["same_fuel", "same_fan"] if p["rule"] == "both" else [p["rule"]]
    cases = p["components"] or ["combined"]
    res = []
    for rule in rules:
        for case in cases:
            s = deg_sweep(eng, SimpleNamespace(sp=tr.sp), case, rule, levels)
            res.append(s)
    r = Result()
    for rule in rules:
        f = _fig("Change of the slow time constant — %s rule" % rule.replace("_", " "), "degradation  [%]", "Δτ slow  [%]")
        for i, s in enumerate([q for q in res if q["rule"] == rule]):
            rows = [w for w in s["rows"] if w.get("converged")]
            f.add_trace(go.Scatter(x=[100 * w["level"] for w in rows], y=[w.get("dtau_slow_pct", 0) for w in rows], name=COMP_LABEL[s["case"]],
                                   mode="lines+markers", line=dict(color=C[i % 11], dash=DASH[i % 11]), marker=dict(symbol=SYM[i % 11])))
        f.add_hline(y=0, line=dict(color="#999"))
        r.figures.append(f)
    f = _fig("Eigenvalue paths as wear grows (marker size = wear)", "Re(λ)  [1/s]", "Im(λ)  [1/s]", 420)
    for i, s in enumerate([q for q in res if q["rule"] == rules[0]]):
        rows = [w for w in s["rows"] if w.get("converged")]
        for mode in (0, 1):
            lams = [sorted(w["lam"], key=lambda z: (abs(z.real), -z.imag))[mode] for w in rows]
            f.add_trace(go.Scatter(x=[z.real for z in lams], y=[z.imag for z in lams], mode="lines+markers", showlegend=(mode == 0),
                                   name=COMP_LABEL[s["case"]], line=dict(color=C[i % 11], dash=DASH[i % 11]),
                                   marker=dict(size=[6 + 2 * k for k in range(len(lams))], symbol=SYM[i % 11])))
    r.figures.append(f)
    for rule, key, lab in (("same_fan", "fuel_penalty_pct", "extra fuel to keep the same fan speed  [%]"),
                           ("same_fuel", "thrust_change_pct", "thrust change at the same fuel flow  [%]")):
        if rule not in rules:
            continue
        f = _fig("Performance cost — %s rule" % rule.replace("_", " "), "degradation  [%]", lab)
        for i, s in enumerate([q for q in res if q["rule"] == rule]):
            rows = [w for w in s["rows"] if w.get("converged")]
            f.add_trace(go.Scatter(x=[100 * w["level"] for w in rows], y=[w.get(key, 0) for w in rows], name=COMP_LABEL[s["case"]],
                                   mode="lines+markers", line=dict(color=C[i % 11], dash=DASH[i % 11]), marker=dict(symbol=SYM[i % 11])))
        r.figures.append(f)
    hdr = ["rule", "component", "Δτ slow % at max wear", "Δτ fast %", "fuel change %", "thrust change %", "d Re(λ slow)/dθ  [1/s]", "converged"]
    rows = []
    for s in res:
        conv = [w for w in s["rows"] if w.get("converged")]
        last = conv[-1] if conv else {}
        rows.append([s["rule"].replace("_", " "), COMP_LABEL[s["case"]], "%.2f" % last.get("dtau_slow_pct", float("nan")),
                     "%.2f" % last.get("dtau_fast_pct", float("nan")), "%.2f" % last.get("fuel_penalty_pct", float("nan")),
                     "%.2f" % last.get("thrust_change_pct", float("nan")),
                     "%.3f" % s["dRe_lam_slow_dtheta"] if s["dRe_lam_slow_dtheta"] is not None else "-", "yes" if s["all_converged"] else "NO"])
    r.table = (hdr, rows)
    big = max(res, key=lambda s: abs(([w for w in s["rows"] if w.get("converged")] or [{}])[-1].get("dtau_slow_pct", 0)))
    r.tiles = [("operating point", tr.label, ""), ("largest effect on τ slow", COMP_LABEL[big["case"]], big["rule"].replace("_", " "))]
    if any(abs(z.imag) > 1e-12 for z in sim.eig_info(tr.A, tr.sp.x0)["lam"]):
        r.notes.append("This point has a complex eigenvalue pair; wear can split it into two real eigenvalues, which makes τ slow jump.")
    return r


# ------------------------------------------------------------------------------------------------ 5. Gauss-Seidel
def _iterate(A: np.ndarray, b: np.ndarray, method: str, omega: float, x0: np.ndarray, tol: float, max_iter: int) -> list:
    """Own Jacobi / Gauss-Seidel / SOR sweeps for A x = b (SOR and Jacobi are extensions beyond the syllabus)."""
    x = x0.astype(float).copy()
    hist = [x.copy()]
    n = len(b)
    for _ in range(max_iter):
        old = x.copy()
        for i in range(n):
            src = old if method == "jacobi" else x
            s = b[i] - sum(A[i, j] * src[j] for j in range(n) if j != i)
            new = s / A[i, i]
            x[i] = new if method == "jacobi" else (1 - omega) * x[i] + omega * new
        hist.append(x.copy())
        if np.max(np.abs(x - old)) <= tol * max(1.0, np.max(np.abs(x))):
            break
    return hist


def run_gs(p: dict) -> Result:
    tr = _point(p)
    A, B = tr.A.copy(), tr.B.ravel().copy()
    du = float(p["step_pct"]) / 100.0 * tr.sp.ctrl.Wf
    if p["form"] == "normalized":
        x0s = tr.sp.x0
        A = normalized_A(A, x0s)
        B = B / x0s
    b = -B * du
    exact = mc.steady_gain(A, B.reshape(2, 1), du)
    meth = p["method"]
    omega = 1.0 if meth != "sor" else float(p["omega"])
    start = np.zeros(2) if p["x0"] == "zero" else -b / np.diag(A)
    hist = _iterate(A, b, "jacobi" if meth == "jacobi" else "gs", omega, start, float(p["tol"]), int(p["max_iter"]))
    if meth == "gs":                     # cross-check with the project's own Gauss-Seidel (mathcore)
        x_mc, _h, _i = mc.gauss_seidel(A, b, x0=start, tol=float(p["tol"]), max_iter=int(p["max_iter"]))
    err = [float(np.max(np.abs(h - exact)) / np.max(np.abs(exact))) for h in hist]
    rho_gs = mc.gs_spectral_radius_2x2(A)
    rho_j = math.sqrt(rho_gs)
    rho = {"gs": rho_gs, "jacobi": rho_j, "sor": float(max(abs(np.linalg.eigvals(_sor_matrix(A, omega)))))}[meth]
    unit = "rpm" if p["form"] == "rpm" else "fraction of speed"
    r = Result()
    f = _fig("Iterates in the (δN_LP, δN_HP) plane", "δN_LP  [%s]" % unit, "δN_HP  [%s]" % unit, 420)
    H = np.array(hist)
    f.add_trace(go.Scatter(x=H[:, 0], y=H[:, 1], mode="lines+markers+text", text=[str(k) for k in range(len(H))],
                           textposition="top right", name="iterates k", line=dict(color=C[0])))
    f.add_trace(go.Scatter(x=[exact[0]], y=[exact[1]], mode="markers", name="direct −A⁻¹B·δu", marker=dict(symbol="star", size=16, color=C[1])))
    f2 = _fig("Convergence: error vs iteration", "iteration k", "relative error", 380)
    f2.update_yaxes(type="log", exponentformat="power")
    k = np.arange(len(err))
    f2.add_trace(go.Scatter(x=k, y=np.maximum(err, 1e-17), mode="lines+markers", name="measured", line=dict(color=C[0])))
    f2.add_trace(go.Scatter(x=k, y=np.maximum(err[0] * rho ** k, 1e-17), mode="lines", name="theory ρᵏ (ρ = %.4f)" % rho,
                            line=dict(color=C[1], dash="dash")))
    r.figures = [f, f2]
    dd = bool(mc.is_diag_dominant(A))
    r.tiles = [("operating point", tr.label, ""), ("fuel step δu", "%+.4f lbm/s" % du, "%+.1f %% of W_f" % float(p["step_pct"])),
               ("direct solution", "[%.4g, %.4g]" % tuple(exact), unit), ("iterations", str(len(hist) - 1), "to tol %g" % float(p["tol"])),
               ("spectral radius ρ", "%.4f" % rho, "< 1 means it converges"), ("diagonally dominant?", "yes" if dd else "no", p["form"] + " form"),
               ("final error vs direct", "%.1e" % err[-1], "")]
    if meth == "gs":
        r.tiles.append(("own GS (mathcore) vs this loop", "%.1e" % float(np.max(np.abs(x_mc - hist[-1]))), "should be ~0"))
    r.table = (["k", "x1 = δN_LP", "x2 = δN_HP", "relative error"], [[str(i), "%.6g" % h[0], "%.6g" % h[1], "%.2e" % e] for i, (h, e) in enumerate(zip(hist, err))])
    r.notes = ["For a 2x2 system Gauss–Seidel's spectral radius is |a12·a21 / (a11·a22)| and Jacobi's is its square root; "
               "SOR with ω ≠ 1 is an extension beyond the syllabus."]
    return r


def _sor_matrix(A: np.ndarray, omega: float) -> np.ndarray:
    D = np.diag(np.diag(A))
    L = np.tril(A, -1)
    U = np.triu(A, 1)
    return np.linalg.solve(D + omega * L, (1 - omega) * D - omega * U)


# ------------------------------------------------------------------------------------------------ 6. linear vs nonlinear
def run_linnl(p: dict) -> Result:
    tr = _point(p)
    eng = load_engine()
    sp = tr.sp
    ei = sim.eig_info(tr.A, sp.x0)
    t_end = float(p["duration"]) * ei["tau_slow"]
    t = np.linspace(0, t_end, 161)
    steps = sorted(float(s) for s in (p["steps"] or ["1"]))
    r = Result()
    figs = [_fig("Fan spool N_LP: response divided by step size", "time  [s]", "(δN/N₀)/(δW_f/W_f₀)  [-]"),
            _fig("Core spool N_HP: response divided by step size", "time  [s]", "(δN/N₀)/(δW_f/W_f₀)  [-]")]
    errs = []
    lin_done = False
    for i, s in enumerate(steps):
        frac = s / 100.0
        wf = sp.ctrl.Wf * (1 + frac)
        state = {"z": np.array(sp.z0)}

        def rhs(_t, x):
            if p["actuators"] == "schedule":
                ncf = eng.Nc_fan_of(x[0], sp.env)
                ctrl = Controls(wf, eng.schedule_VAFN(ncf, sp.env.MN), eng.schedule_VBV(ncf, sp.env.MN))
            else:
                ctrl = Controls(wf, sp.ctrl.VAFN, sp.ctrl.VBV)
            z, out, info = eng.solve_flow(x, ctrl, sp.env, sp.theta, tol=1e-11, z0=state["z"], jac=tr.jac)
            state["z"] = z
            return [out["Ndot_LP"], out["Ndot_HP"]]
        try:
            sol = solve_ivp(rhs, (0, t_end), sp.x0, t_eval=t, rtol=1e-8, atol=1e-6, first_step=0.01 * ei["tau_fast"], max_step=0.5 * ei["tau_fast"])
            nl = sol.y.T - sp.x0
            if not sol.success or nl.shape[0] != len(t):
                raise RuntimeError(sol.message)
        except Exception as exc:
            r.notes.append("Step %+.0f %%: nonlinear model could not be integrated (%s)." % (s, exc))
            continue
        lin = mc.step_response(tr.A, tr.B, frac * sp.ctrl.Wf, t)
        e = max(float(np.max(np.abs(nl[:, j] - lin[:, j])) / np.max(np.abs(nl[:, j]))) for j in range(2))
        errs.append((s, e))
        for j in range(2):
            figs[j].add_trace(go.Scatter(x=t, y=nl[:, j] / (frac * sp.x0[j]), name="nonlinear %+.0f %%" % s, mode="lines+markers",
                                         line=dict(color=C[i % 11], dash=DASH[i % 11]), marker=dict(symbol=SYM[i % 11], size=5, maxdisplayed=12)))
            if not lin_done:
                figs[j].add_trace(go.Scatter(x=t, y=lin[:, j] / (frac * sp.x0[j]), name="linear model (any step)", line=dict(color="#000", dash="dot", width=3)))
        lin_done = True
    f3 = _fig("Linear-model error vs step size", "fuel step  [%]", "max error  [%]")
    f3.add_trace(go.Scatter(x=[s for s, _ in errs], y=[100 * e for _, e in errs], mode="lines+markers", name="error", line=dict(color=C[0])))
    f3.add_hline(y=2, line=dict(color=C[1], dash="dash"), annotation_text="2 %")
    r.figures = figs + [f3]
    r.tiles = [("operating point", tr.label, ""), ("τ slow / τ fast", "%.2f / %.2f s" % (ei["tau_slow"], ei["tau_fast"]), "")]
    for s, e in errs:
        r.tiles.append(("error, %+.0f %% step" % s, "%.2f %%" % (100 * e), "within 2 %" if e <= 0.02 else "above 2 %"))
    r.notes.append("Nozzle (VAFN) and bleed (VBV): %s." % ("held at their steady values, as in the linear model" if p["actuators"] == "held"
                                                          else "following NASA's schedules - the linear model does not include this"))
    return r


# ------------------------------------------------------------------------------------------------ 7. throttle transient
def run_transient(p: dict) -> Result:
    env, theta = _env(p), _theta(p)
    sched = [(0.0, float(p["p_start"]) / 100.0), (float(p["t_step"]), float(p["p_end"]) / 100.0)]
    rec = sim.simulate(env, float(p["p_start"]) / 100.0, sched, float(p["duration"]), theta, float(p["kp_mult"]), float(p["ki_mult"]),
                       {k: (k in (p["limiters"] or [])) for k in sim.LIMITERS}, float(p["demand_rate"]))
    t = np.array(rec["t"])
    r = Result()
    if rec.get("error"):
        r.notes.append(rec["error"])
    lim = rec["limits"]
    f1 = _fig("Corrected fan speed: demand vs engine", "time  [s]", "Nc_fan  [rpm]")
    f1.add_trace(go.Scatter(x=t, y=rec["Nc_dem"], name="demand (from power lever)", line=dict(color="#555", dash="dash")))
    f1.add_trace(go.Scatter(x=t, y=rec["Nc_fan"], name="engine", line=dict(color=C[0], width=3)))
    f2 = _fig("Fuel flow and the Wf/Ps3 acceleration limit", "time  [s]", "W_f  [lbm/s]")
    f2.add_trace(go.Scatter(x=t, y=rec["Wf"], name="fuel flow", line=dict(color=C[1], width=3)))
    f2.add_trace(go.Scatter(x=t, y=rec["RU_cap"], name="acceleration limit (RU max × Ps3)", line=dict(color="#999", dash="dot")))
    f3 = _fig("Net thrust", "time  [s]", "F_net  [lbf]")
    f3.add_trace(go.Scatter(x=t, y=rec["Fnet"], name="thrust", line=dict(color=C[2], width=3)))
    f4 = _fig("Temperatures and pressure vs NASA limits", "time  [s]", "T45 [°R]  /  Ps3 [psia]")
    f4.add_trace(go.Scatter(x=t, y=rec["T45"], name="T45 (LPT inlet)", line=dict(color=C[7])))
    f4.add_hline(y=lim["T45max"], line=dict(color=C[7], dash="dash"), annotation_text="T45 max")
    f4.add_trace(go.Scatter(x=t, y=rec["Ps3"], name="Ps3 (burner)", line=dict(color=C[6], dash="dashdot")))
    f4.add_hline(y=lim["Ps3min"], line=dict(color=C[6], dash="dot"), annotation_text="Ps3 min (idle)")
    f5 = _fig("Stall margins", "time  [s]", "stall margin  [%]")
    for i, k in enumerate(("SM_fan", "SM_lpc", "SM_hpc")):
        f5.add_trace(go.Scatter(x=t, y=rec[k], name=k.replace("SM_", "").upper(), line=dict(color=C[i], dash=DASH[i])))
    f5.add_hline(y=0, line=dict(color="#c00"), annotation_text="stall")
    loops = list(dict.fromkeys(rec["loop"]))
    f6 = _fig("Which controller loop is in charge", "time  [s]", "", 260)
    f6.add_trace(go.Scatter(x=t, y=[loops.index(l) for l in rec["loop"]], mode="lines", line=dict(color=C[3], width=4, shape="hv"), name="active loop"))
    f6.update_yaxes(tickmode="array", tickvals=list(range(len(loops))), ticktext=[sim.LIMITER_LABELS.get(l, l) for l in loops])
    r.figures = [f1, f2, f3, f4, f5, f6]
    F = np.array(rec["Fnet"])
    i0 = int(np.searchsorted(t, float(p["t_step"])))
    dF = F[-1] - F[i0]
    tiles = [("thrust before → after", "%.0f → %.0f lbf" % (F[i0], F[-1]), "")]
    if abs(dF) > 50:
        reach = np.where(np.abs(F[i0:] - F[i0]) >= 0.95 * abs(dF))[0]
        if len(reach):
            tiles.append(("time to 95 % of thrust change", "%.2f s" % (t[i0 + reach[0]] - t[i0]), "certification target ≈ 5 s"))
    nc = np.array(rec["Nc_fan"])
    over = (np.max(nc[i0:]) - nc[-1]) / max(abs(nc[-1] - nc[i0]), 1e-9) * 100 if p["p_end"] > p["p_start"] else 0.0
    tiles += [("fan-speed overshoot", "%.1f %%" % max(over, 0.0), ""), ("peak T45", "%.0f °R" % max(rec["T45"]), "limit %.0f" % lim["T45max"]),
              ("lowest HPC stall margin", "%.1f %%" % min(rec["SM_hpc"]), ""), ("loops used", ", ".join(loops), "")]
    r.tiles = tiles
    r.notes.append("Controller: NASA baseline structure, gains × %.2f (P) and × %.2f (I); limiters on: %s." % (
        float(p["kp_mult"]), float(p["ki_mult"]), ", ".join(p["limiters"]) or "none"))
    return r


# ------------------------------------------------------------------------------------------------ registry
LIM_OPTS = [(k, sim.LIMITER_LABELS[k]) for k in sim.LIMITERS]
COMP_OPTS = [(k, COMP_LABEL[k]) for k in list(HEALTH_KEYS) + ["combined"]]
TOL_OPTS = [(v, v) for v in ("1e-13", "1e-11", "1e-9", "1e-7", "1e-6", "1e-5", "1e-4", "1e-3")]

EXPERIMENTS = [
    Experiment("eigmap", "Eigenvalue map", "Eigenvalue map", "Jacobians, eigenvalues, stability (report Layer 1, objectives O1-O2)",
               "Linearizes the engine at several power settings and plots where the eigenvalues of A sit.",
               ["Are all eigenvalues left of the red line (stable)?", "Does τ slow grow at low power (engine slower)?",
                "Does a complex pair appear anywhere (discriminant < 0)?"],
               point_params(0, 0, 0, 100, 0)[:3] + [point_params()[4],
                P("n_points", "Number of power settings", "num", 10, "", "", 3, 16, 1, group="Sweep"),
                P("p_min", "Lowest power", "num", 0, "%", "0 = idle", 0, 100, 5, group="Sweep"),
                P("p_max", "Highest power", "num", 100, "%", "100 = max", 0, 100, 5, group="Sweep"),
                P("form", "κ(V) computed for", "choice", "normalized", "", "normalized = speeds as fractions of their operating values",
                  options=[("normalized", "normalized states"), ("rpm", "rpm states")], group="Sweep")], run_eigmap),
    Experiment("fd", "Jacobian accuracy (finite differences)", "Jacobian accuracy", "Partial derivatives, Taylor series (Layer 2, objective O3)",
               "Computes A by finite differences with step h at several solver tolerances and measures the eigenvalue error.",
               ["Where is the bottom of each curve (best h)?", "How does the best h move when the solver tolerance is looser?",
                "Forward vs central: which is more accurate at its best h?"],
               point_params(35000, 0.8, 0, 100)[:4] + [
                P("scheme", "Difference scheme", "choice", "both", "", "", options=[("forward", "forward"), ("central", "central"), ("both", "both")], group="Differences"),
                P("tols", "Solver tolerances", "multi", ["1e-13", "1e-9", "1e-6", "1e-4"], "", "inner flow-matching solver stops at max|residual| < tol",
                  options=TOL_OPTS, group="Differences"),
                P("h_min_exp", "Smallest step 10^", "num", -12, "", "", -14, -2, 1, group="Differences"),
                P("h_max_exp", "Largest step 10^", "num", -1, "", "", -6, 0, 1, group="Differences"),
                P("per_decade", "Steps per decade", "num", 2, "", "more = finer curves, slower", 1, 4, 1, group="Differences"),
                P("start", "Inner solver starts from", "choice", "converged", "", "", options=[("converged", "the converged solution (usual practice)"),
                                                                                            ("offset", "a point slightly off the solution")], group="Differences"),
                P("offset_pct", "Offset size (offset start only)", "num", 0.1, "%", "", 0.001, 5, 0.05, group="Differences")], run_fd),
    Experiment("fragility", "Fragility (Bauer–Fike)", "Fragility", "Matrix norms, conditioning, eigenvalues (Layer 3)",
               "Adds thousands of random small errors E to A and watches how far the eigenvalues move compared with the Bauer–Fike bound κ(V)·||E||.",
               ["Does every shift stay inside the circles (the theorem)?", "Where is κ(V) largest across power?",
                "Is the slowest power setting also the most fragile?"],
               point_params(0, 0, 0, 0)[:4] + [
                P("E_norm", "Error size ||E||₂", "num", 1e-3, "1/s", "1e-3 = 0.1 % relative error in the normalized form", 1e-6, 0.5, None, group="Monte Carlo"),
                P("n_samples", "Number of random errors", "num", 20000, "", "", 100, 100000, 100, group="Monte Carlo"),
                P("seed", "Random seed", "num", 20261114, "", "change it to check the result is not luck", 0, 10 ** 9, 1, group="Monte Carlo"),
                P("form", "Matrix studied", "choice", "normalized", "", "", options=[("normalized", "normalized A_n (fractions of speed)"), ("rpm", "A in rpm units")], group="Monte Carlo"),
                P("across_power", "Also sweep power", "choice", "yes", "", "", options=[("yes", "yes"), ("no", "no")], group="Monte Carlo"),
                P("n_points", "Power settings in the sweep", "num", 6, "", "", 3, 12, 1, group="Monte Carlo")], run_fragility),
    Experiment("degradation", "Engine wear (degradation)", "Degradation", "Eigenvalue sensitivity to parameters (Layer 4, objective O4)",
               "Reduces component efficiency or flow capacity step by step, re-trims and re-linearizes, and tracks the eigenvalues.",
               ["Does wear make the engine slower or faster? (the sign is measured, not assumed)",
                "Which component matters most?", "How much extra fuel does wear cost?"],
               point_params(35000, 0.8, 0, 100)[:4] + [
                P("components", "Components to wear", "multi", ["fan_eff", "lpc_eff", "hpc_eff", "hpt_eff", "lpt_eff", "combined"], "", "",
                  options=COMP_OPTS, group="Wear"),
                P("max_level", "Maximum wear", "num", 5, "%", "", 0.5, 10, 0.5, group="Wear"),
                P("n_levels", "Number of wear levels", "num", 6, "", "including 0 %", 2, 11, 1, group="Wear"),
                P("rule", "Compare at", "choice", "both", "", "same fuel = pilot does nothing; same fan speed = controller restores thrust",
                  options=[("same_fuel", "the same fuel flow"), ("same_fan", "the same fan speed"), ("both", "both")], group="Wear")], run_degradation),
    Experiment("gs", "Gauss–Seidel: new steady state", "Gauss–Seidel", "Gauss–Seidel iteration (objective O5)",
               "Solves A·δx_ss = −B·δu for the new steady shaft speeds after a small fuel step, iteratively, and compares with the direct answer.",
               ["How many sweeps to converge?", "Does the error fall like ρᵏ?", "What changes with Jacobi or SOR?"],
               point_params(35000, 0.8, 0, 100) + [
                P("step_pct", "Fuel step", "num", 1.0, "%", "", -20, 20, 0.5, group="Iteration"),
                P("method", "Method", "choice", "gs", "", "", options=[("gs", "Gauss–Seidel"), ("jacobi", "Jacobi (extension)"), ("sor", "SOR (extension)")], group="Iteration"),
                P("omega", "SOR relaxation ω", "num", 1.0, "", "1 = Gauss–Seidel; 0 < ω < 2", 0.1, 1.9, 0.05, group="Iteration"),
                P("x0", "Starting guess", "choice", "zero", "", "", options=[("zero", "zero"), ("diag", "b / diagonal")], group="Iteration"),
                P("tol", "Stop when change <", "num", 1e-10, "", "", 1e-15, 1e-2, None, group="Iteration"),
                P("max_iter", "Max iterations", "num", 50, "", "", 1, 500, 1, group="Iteration"),
                P("form", "Units of the unknowns", "choice", "rpm", "", "", options=[("rpm", "rpm"), ("normalized", "fractions of speed")], group="Iteration")], run_gs),
    Experiment("linnl", "Linear vs nonlinear model", "Linear vs nonlinear", "Taylor series validity, linear ODE systems",
               "Applies fuel steps of different sizes to the full nonlinear engine and to the linear model, and compares.",
               ["If the model were perfectly linear, all scaled curves would lie on the dotted one.", "From which step size does the error exceed 2 %?"],
               point_params(0, 0, 0, 0) + [
                P("steps", "Fuel steps", "multi", ["1", "3", "10", "25"], "%", "", options=[(v, v + " %") for v in ("-25", "-10", "-3", "-1", "1", "3", "10", "25", "50")], group="Steps"),
                P("duration", "Duration", "num", 5, "× τ slow", "", 1, 15, 1, group="Steps"),
                P("actuators", "Nozzle and bleed valve", "choice", "held", "", "", options=[("held", "held (as in the linear model)"), ("schedule", "follow NASA schedules")], group="Steps")], run_linnl),
    Experiment("transient", "Throttle transient with NASA's controller", "Throttle transients", "Closed-loop dynamics (extension)",
               "Moves the power lever and lets NASA's baseline controller (PI + limiters) drive the fuel flow.",
               ["How long to reach 95 % of the thrust change?", "Which limiter takes over during acceleration?", "Do temperatures or stall margins hit limits?"],
               point_params(0, 0, 0, 0)[:3] + [point_params()[4],
                P("p_start", "Power before", "num", 0, "%", "", 0, 100, 5, group="Throttle"),
                P("p_end", "Power after", "num", 100, "%", "", 0, 100, 5, group="Throttle"),
                P("t_step", "Lever moved at", "num", 1.0, "s", "", 0, 20, 0.5, group="Throttle"),
                P("duration", "Run length", "num", 12, "s", "", 2, 60, 1, group="Throttle"),
                P("demand_rate", "Lever speed", "num", 1.0, "full travel per s", "", 0.05, 10, 0.05, group="Throttle"),
                P("kp_mult", "Proportional gain ×", "num", 1.0, "", "1 = NASA's value", 0, 5, 0.1, group="Controller"),
                P("ki_mult", "Integral gain ×", "num", 1.0, "", "1 = NASA's value", 0, 5, 0.1, group="Controller"),
                P("limiters", "Limiters switched on", "multi", list(sim.LIMITERS), "", "", options=LIM_OPTS, group="Controller")], run_transient),
]
BY_ID = {e.id: e for e in EXPERIMENTS}


def defaults(eid: str) -> dict:
    return {q.name: q.default for q in BY_ID[eid].params}


PRESETS = [
    ("map_sls", "eigmap", "Eigenvalue map at sea level", "10 power settings, idle to max, standard day.", {}),
    ("map_cruise", "eigmap", "Eigenvalue map at cruise", "35,000 ft, Mach 0.8, 8 power settings.", {"alt": 35000, "mach": 0.8, "n_points": 8}),
    ("fd_cruise", "fd", "Best finite-difference step at max cruise", "Forward and central, 4 solver tolerances.", {}),
    ("frag_idle", "fragility", "Is idle fragile? (Bauer–Fike)", "20,000 random errors at sea-level idle + power sweep.", {}),
    ("wear_cruise", "degradation", "Engine wear at max cruise", "Five efficiency losses + combined, 0-5 %, both rules.", {}),
    ("wear_sls", "degradation", "Engine wear at sea-level max power", "Same, at take-off power.", {"alt": 0, "mach": 0, "power": 100}),
    ("gs_cruise", "gs", "Gauss–Seidel after a 1 % fuel step", "Max cruise, rpm units, from zero.", {}),
    ("gs_sor", "gs", "SOR vs Gauss–Seidel (extension)", "Same system, ω = 1.2.", {"method": "sor", "omega": 1.2}),
    ("lin_idle", "linnl", "Linear vs nonlinear at idle", "Fuel steps 1, 3, 10, 25 %.", {}),
    ("lin_max", "linnl", "Linear vs nonlinear at max power", "Same at sea-level max power.", {"power": 100}),
    ("burst", "transient", "Throttle burst: idle → max", "Sea level, NASA controller.", {}),
    ("chop", "transient", "Throttle chop: max → idle", "Sea level.", {"p_start": 100, "p_end": 0}),
    ("hotday", "transient", "Hot-day take-off burst", "Sea level, +27 F (NASA's hot day).", {"dT": 27}),
    ("worn_burst", "transient", "Worn engine burst (3 % wear)", "Same burst with all components 3 % worse.", {"health": 3}),
    ("cruise_step", "transient", "Cruise throttle step 70 → 90 %", "35,000 ft, Mach 0.8.", {"alt": 35000, "mach": 0.8, "p_start": 70, "p_end": 90, "duration": 10}),
    ("slow_ctrl", "transient", "Burst with a slow controller (gains × 0.3)", "Shows what the gains do.", {"kp_mult": 0.3, "ki_mult": 0.3, "duration": 20}),
]
PRESET_BY_ID = {p[0]: p for p in PRESETS}


def preset_params(pid: str) -> dict:
    _pid, eid, _t, _d, over = PRESET_BY_ID[pid]
    return dict(defaults(eid), **over)


def run(eid: str, params: dict) -> Result:
    """Run an experiment safely: errors come back as a message, never as a crash."""
    try:
        return BY_ID[eid].run(params)
    except Exception as exc:  # noqa: BLE001 - shown to the user
        return Result(error="%s: %s" % (type(exc).__name__, exc))
