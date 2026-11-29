"""Acceptance tests for the Turbofan Virtual Lab (twin/sim.py, twin/experiments.py, twin/app.py).

Run:  python -m tests.test_lab          quick: one preset per experiment (about 1 min, used by ./run.sh verify)
      python -m tests.test_lab --full   all 16 Simulator presets as shipped (about 3 min)
Checks: the Simulator presets run; the live simulation starts steady, follows the power lever,
flight-condition and wear changes, manual fuel steps behave physically, the "linearize here" model is stable
and matches the study's eigenvalues at the same point; the app builds and its page has every tab.
Course topics: ODE initial-value problems (Euler stepping), equilibria, linearization, eigenvalues.
"""
from __future__ import annotations

import sys
import time

import numpy as np

fails = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global fails
    fails += (not ok)
    print("%s lab: %s%s" % ("PASS" if ok else "FAIL", name, (" (%s)" % detail) if detail else ""), flush=True)


def run_for(L, seconds: float) -> None:
    """Advance the live simulation by `seconds` of model time (no wall clock)."""
    for _ in range(int(round(seconds / L_DT))):
        if not L._one_step():
            break


def main() -> int:
    global L_DT
    from twin import experiments as X
    from twin import sim

    L_DT = sim.DT

    # 1. the presets in the Simulator tab run without error (quick: one per experiment, wear sweep shortened)
    full = "--full" in sys.argv
    quick = {"map_cruise": {}, "fd_cruise": {}, "frag_idle": {}, "wear_cruise": {"n_levels": 3, "components": ["hpc_eff", "combined"]},
             "gs_cruise": {}, "lin_max": {}, "cruise_step": {}}
    for pid, eid, title, _d, _o in X.PRESETS:
        if not full and pid not in quick:
            continue
        par = X.preset_params(pid)
        if not full:
            par.update(quick[pid])
        t0 = time.perf_counter()
        r = X.run(eid, par)
        check("preset '%s' runs%s" % (title, "" if full or not quick[pid] else " (shortened)"), not r.error and len(r.figures) > 0,
              "%.1f s, %d figures%s" % (time.perf_counter() - t0, len(r.figures), "" if not r.error else ", " + str(r.error)[:80]))

    # 2. live simulation: steady start
    L = sim.LiveSim()
    L.update({"mode": "auto", "power": 50.0, "alt": 0.0, "mach": 0.0, "dT": 0.0})
    L.reset()
    L.running = True
    s0 = L.snapshot()
    run_for(L, 3.0)
    s1 = L.snapshot()
    drift = abs(s1["N_HP"] - s0["N_HP"]) / s0["N_HP"]
    check("starts in a steady state (3 s with no input change)", drift < 2e-3, "N_HP drift %.2e" % drift)

    # 3. power lever 50 -> 100 %: thrust rises, controller holds the limits
    f0 = s1["Fnet"]
    L.update({"power": 100.0})
    run_for(L, 10.0)
    s2 = L.snapshot()
    check("power lever up raises thrust", s2["Fnet"] > 1.3 * f0, "%.0f -> %.0f lbf" % (f0, s2["Fnet"]))
    check("max power: core speed within N3max", s2["N_HP"] <= 22500 * 1.002, "N_HP %.0f rpm" % s2["N_HP"])
    check("max power: fan speed within N1max", s2["N_fan"] <= 2300 * 1.002, "N_fan %.0f rpm" % s2["N_fan"])
    check("max power: T45 within T45max", s2["T45"] <= 2414 * 1.002, "T45 %.0f R" % s2["T45"])
    check("max power: tracks the demand", abs(s2["Nc_fan"] - s2["Nc_dem"]) / s2["Nc_dem"] < 0.01 or s2["loop"] != "fan speed",
          "Nc %.0f vs demand %.0f, loop %s" % (s2["Nc_fan"], s2["Nc_dem"], s2["loop"]))

    # 4. power lever back to idle: thrust falls, engine stays inside the valid range
    L.update({"power": 0.0})
    run_for(L, 12.0)
    s3 = L.snapshot()
    check("power lever down lowers thrust and keeps running", L.running and s3["Fnet"] < 0.5 * s2["Fnet"],
          "%.0f -> %.0f lbf" % (s2["Fnet"], s3["Fnet"]))

    # 5. flight condition change is flown smoothly (climb to 10,000 ft, Mach 0.4)
    L.update({"power": 80.0})
    run_for(L, 6.0)
    sa = L.snapshot()
    L.update({"alt": 10000.0, "mach": 0.4})
    run_for(L, 12.0)
    sb = L.snapshot()
    check("climb to 10,000 ft / M0.4 is flown and the engine keeps running",
          L.running and abs(sb["alt"] - 10000) < 1 and abs(sb["mach"] - 0.4) < 1e-6, "alt %.0f ft, M%.2f" % (sb["alt"], sb["mach"]))
    check("thinner air at altitude lowers burner pressure", sb["Ps3"] < sa["Ps3"], "Ps3 %.0f -> %.0f psia" % (sa["Ps3"], sb["Ps3"]))

    # 6. wear: same power setting, worn engine runs hotter
    L.update({"alt": 0.0, "mach": 0.0, "power": 70.0})
    run_for(L, 20.0)
    sc = L.snapshot()
    L.update({"health": {k: 5.0 for k in sim.HEALTH_KEYS}})
    run_for(L, 12.0)
    sd = L.snapshot()
    check("5 % wear on every component applied smoothly", L.running and all(abs(v - 5.0) < 1e-6 for v in sd["health"].values()),
          "health %s" % sorted(set(round(v, 3) for v in sd["health"].values())))
    check("worn engine runs hotter at the same fan-speed demand", sd["T45"] > sc["T45"], "T45 %.0f -> %.0f R" % (sc["T45"], sd["T45"]))
    L.update({"health": {k: 0.0 for k in sim.HEALTH_KEYS}})

    # 7. manual fuel: -5 % step lowers speed, +5 % raises it (open loop, sea level)
    L.update({"alt": 0.0, "mach": 0.0, "power": 60.0})
    L.reset()
    L.running = True
    L.update({"mode": "manual"})
    run_for(L, 1.0)
    n0 = L.snapshot()["Nc_fan"]
    L.fuel_pulse(-5)
    run_for(L, 8.0)
    n1 = L.snapshot()["Nc_fan"]
    check("manual fuel -5 % lowers fan speed", n1 < n0 - 5, "%.0f -> %.0f rpm corr." % (n0, n1))
    L.fuel_pulse(+5)
    run_for(L, 8.0)
    n2 = L.snapshot()["Nc_fan"]
    check("manual fuel +5 % raises fan speed again", n2 > n1 + 5, "%.0f -> %.0f rpm corr." % (n1, n2))

    # 8. linearize here at a steady state: stable, and matches the study's trim at the same point
    L.update({"mode": "auto", "power": 100.0, "health": {k: 0.0 for k in sim.HEALTH_KEYS}})
    L.reset()
    lin = L.linearize_here()
    tr = sim.trim_at(sim.Env(0.0, 0.0, 0.0), 1.0, sim.health_dict(0.0, {k: 0.0 for k in sim.HEALTH_KEYS}))
    ref = sorted(np.linalg.eigvals(tr.A).real)
    got = sorted(np.real(lin["lam"]))
    err = max(abs(a - b) / abs(b) for a, b in zip(got, ref))
    check("'Linearize now' gives a stable 2x2 model", lin["stable"], "eigenvalues %s" % ", ".join("%.3f" % v for v in got))
    check("'Linearize now' matches the study's eigenvalues at the same point", err < 1e-3, "max rel. error %.1e" % err)

    # 9. tick() runs at least real time at 1x
    L.running = True
    L.update({"speed": 1.0})
    L.tick()
    time.sleep(0.12)
    t0 = L.t
    w0 = time.perf_counter()
    for _ in range(10):
        time.sleep(0.12)
        L.tick()
    rate = (L.t - t0) / (time.perf_counter() - w0)
    check("live simulation keeps up with real time at 1x", rate > 0.9, "%.2f s model per s wall" % rate)

    # 10. the app builds and serves a page with every tab
    from twin import app as A
    dash_app = A.build_app()
    client = dash_app.server.test_client()
    resp = client.get("/")
    check("app page is served (HTTP 200)", resp.status_code == 200 and b"_dash" in resp.data, "status %d" % resp.status_code)
    layout = str(dash_app.layout)
    missing = [t for t in ("Simulator", "Live engine") + tuple(e.title for e in X.EXPERIMENTS) if t not in layout]
    check("app layout has the Simulator, Live engine and all experiment tabs", not missing, "missing: %s" % missing if missing else "")

    print("%s lab: %d checks failed" % ("PASS" if fails == 0 else "FAIL", fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
