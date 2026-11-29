"""Cross-checks of the OWN math core against numpy / scipy / sympy.

Run:  cd $P && python -m tests.test_mathcore
Prints one `PASS ...` / `FAIL ...` line per check and exits with code 1 on any FAIL.

Tolerance policy (stated once, used everywhere below):
  * TOL = 1e-10 (relative to max(1, size of the quantity)) for every WELL-CONDITIONED case.
  * Eigenvalues of a nearly defective matrix are themselves ill-conditioned: a rounding
    error of size u in A moves them by up to kappa2(V)*u (Bauer-Fike) and, at an exactly
    repeated root, by sqrt(u). numpy/LAPACK and the closed formula then legitimately differ
    by that much, so for those cases the bound is max(TOL, 50 u kappa2(V) ||A||) and, for
    matrices that are defective to working precision, 1e-7 (~ sqrt(u)); both are reported
    separately.
  * solve_ivp is an approximate integrator. It is driven exactly to every output time
    (DOP853, rtol 1e-13) because its dense-output interpolation (`t_eval`) is only accurate
    to about 1e-8 on the stiffer cases; with that, 1e-10 holds. Systems with
    |lam|_max * t_end > 2000 are too stiff for an explicit integrator (millions of steps)
    and are compared only with the exact augmented-matrix exponential.

Course topic: (none - test harness)
"""
from __future__ import annotations

import inspect
import sys
import time

import numpy as np
import scipy.linalg
import sympy as sp
from scipy.integrate import solve_ivp

from eigenmap import mathcore as mc
from eigenmap.config import BASE_SEED

TOL = 1e-10
EPS = float(np.finfo(float).eps)
RESULTS: list[tuple[bool, str]] = []


def check(ok: bool, claim: str, value, limit) -> None:
    """Record and print one PASS/FAIL line.

    Course topic: (none - test harness)
    """
    ok = bool(ok)
    v = f"{value:.3e}" if isinstance(value, (float, np.floating)) else str(value)
    lim = f"{limit:.3e}" if isinstance(limit, (float, np.floating)) else str(limit)
    print(f"{'PASS' if ok else 'FAIL'} test_mathcore: {claim} ({v} vs {lim})")
    RESULTS.append((ok, claim))


# ---------------------------------------------------------------------------
# Test matrices
# ---------------------------------------------------------------------------
def random_stable(rng: np.random.Generator, n: int) -> list[np.ndarray]:
    """n random real 2x2 matrices with tr < 0 and det > 0 (rejection sampling).

    Course topic: Stability
    """
    out = []
    while len(out) < n:
        A = rng.uniform(-3.0, 3.0, size=(2, 2)) * 10.0 ** rng.uniform(-1.0, 1.0)
        if A[0, 0] + A[1, 1] < 0.0 and np.linalg.det(A) > 0.0:
            out.append(A)
    return out


EDGE = {
    # --- well-conditioned or exactly structured ---
    "complex pair -1+-5i": np.array([[-1.0, -5.0], [5.0, -1.0]]),
    "complex pair, lightly damped": np.array([[-0.01, 2.0], [-2.0, -0.01]]),
    "pure rotation (+-i)": np.array([[0.0, 1.0], [-1.0, 0.0]]),
    "upper triangular": np.array([[-2.0, 7.0], [0.0, -0.5]]),
    "lower triangular": np.array([[-0.5, 0.0], [3.0, -4.0]]),
    "diagonal": np.array([[-3.0, 0.0], [0.0, -1.0]]),
    "scalar -2I": np.array([[-2.0, 0.0], [0.0, -2.0]]),
    "symmetric close eigenvalues": np.array([[-1.0, 1e-6], [1e-6, -1.0]]),
    "saddle +-1": np.array([[0.0, 1.0], [1.0, 0.0]]),
    "singular": np.array([[1.0, 2.0], [2.0, 4.0]]),
    "zero": np.zeros((2, 2)),
    "widely separated": np.array([[-1e4, 1.0], [2.0, -1e-3]]),
    "anchor idle": np.array([[-0.38, -0.0008], [0.26, -0.34]]),
    "anchor mid": np.array([[-0.85, 0.032], [0.32, -0.64]]),
    "anchor cruise": np.array([[-1.7, 0.1], [0.6, -1.1]]),
    "anchor idle flipped": np.array([[-0.38, -0.0018], [0.26, -0.34]]),
    # --- nearly equal eigenvalues / nearly defective ---
    "near-defective gap 2e-3": np.array([[-1.0, 1.0], [1e-6, -1.0]]),
    "near-defective gap 2e-5": np.array([[-1.0, 1.0], [1e-10, -1.0]]),
    "near-defective complex": np.array([[-1.0, 1.0], [-1e-10, -1.0]]),
    "near-defective gap 2e-7": np.array([[-1.0, 1.0], [1e-14, -1.0]]),
    "Jordan block (defective)": np.array([[-1.0, 1.0], [0.0, -1.0]]),
    "Jordan block lower (defective)": np.array([[-0.7, 0.0], [2.5, -0.7]]),
}


def np_eig_sorted(A: np.ndarray) -> np.ndarray:
    """numpy eigenvalues put in the ordering convention of mathcore.eig2x2.

    Course topic: Eigenvalues
    """
    w = np.linalg.eigvals(A).astype(complex)
    if np.any(np.abs(w.imag) > 0.0):
        return np.array(sorted(w, key=lambda z: -z.imag))
    return np.array(sorted(w, key=lambda z: (abs(z.real), -z.real)))


def kappa_np(A: np.ndarray) -> float:
    """Condition number of numpy's eigenvector matrix (inf-safe).

    Course topic: Matrix norms and conditioning
    """
    _, V = np.linalg.eig(A)
    with np.errstate(all="ignore"):
        k = np.linalg.cond(V, 2)
    return float(k) if np.isfinite(k) else float("inf")


def size(A: np.ndarray) -> float:
    """max(1, ||A||_2) - the scale used for relative comparisons.

    Course topic: Matrix norms and conditioning
    """
    return max(1.0, float(np.linalg.norm(A, 2)))


# ---------------------------------------------------------------------------
# 1. Eigenvalues, eigenvectors, diagonalization
# ---------------------------------------------------------------------------
def test_eigen(mats: list[np.ndarray], names: list[str]) -> None:
    """eig2x2 / eigvec2x2 / diagonalize / time_constants / is_stable2x2 vs numpy.

    Course topic: Eigenvalues
    """
    worst_well = worst_ill_ratio = worst_def = 0.0
    n_well = n_ill = n_def = 0
    worst_poly = worst_resid = worst_align = worst_recon = worst_unit = worst_tau = 0.0
    n_align = n_recon = 0
    order_ok = info_ok = stable_ok = defect_ok = True
    for A, name in zip(mats, names):
        lam, info = mc.eig2x2(A)
        ref = np_eig_sorted(A)
        sc = size(A)
        # both possible pairings (numpy may order a numerically repeated pair either way)
        err = min(np.max(np.abs(lam - ref)), np.max(np.abs(lam - ref[::-1]))) / sc
        V = mc.eigvec2x2(A, lam)
        kap = mc.kappa2(V)
        if kap < 1e3:
            n_well += 1
            worst_well = max(worst_well, err)
        elif kap < 1e7:
            n_ill += 1
            worst_ill_ratio = max(worst_ill_ratio, err / max(TOL, 50.0 * EPS * kap))
        else:
            n_def += 1
            worst_def = max(worst_def, err)
        # identities that do not need numpy: lam solves the characteristic equation
        tr, det = A[0, 0] + A[1, 1], A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]
        worst_poly = max(worst_poly, max(abs(z * z - tr * z + det) for z in lam) / sc ** 2)
        info_ok &= (abs(info["tr"] - tr) <= 1e-15 * sc and abs(info["det"] - det) <= 1e-15 * sc ** 2
                    and abs(info["disc"] - (tr * tr - 4 * det)) <= 1e-12 * sc ** 2)
        # ordering convention
        if lam[0].imag != 0.0:
            order_ok &= lam[0].imag > 0.0 and lam[1] == np.conj(lam[0])
        else:
            order_ok &= abs(lam[0].real) <= abs(lam[1].real)
        # eigenvectors: residual A v = lam v, unit norm, same direction as numpy
        for i in range(2):
            v = V[:, i]
            worst_resid = max(worst_resid, np.linalg.norm(A @ v - lam[i] * v) / sc)
            worst_unit = max(worst_unit, abs(np.linalg.norm(v) - 1.0))
        if kap < 1e3 and abs(lam[0] - lam[1]) > 1e-8 * sc:      # eigenvectors unique only then
            w_np, V_np = np.linalg.eig(A)
            for i in range(2):
                j = int(np.argmin(np.abs(w_np - lam[i])))
                worst_align = max(worst_align, abs(abs(np.vdot(V_np[:, j], V[:, i])) - 1.0))
            n_align += 1
        # diagonalization A = P D P^-1
        try:
            P, D, Pinv = mc.diagonalize(A)
            if kap < 1e3:
                worst_recon = max(worst_recon, np.max(np.abs(P @ D @ Pinv - A)) / sc,
                                  np.max(np.abs(P @ Pinv - np.eye(2))))
                n_recon += 1
            defect_ok &= "(defective)" not in name
        except mc.DefectiveMatrixError:
            defect_ok &= "(defective)" in name
        # time constants and stability
        ts, tf = mc.time_constants(lam)
        if np.all(ref.real < 0.0) and kap < 1e3:
            t_ref = sorted(-1.0 / ref.real, reverse=True)
            worst_tau = max(worst_tau, abs(ts - t_ref[0]) / t_ref[0], abs(tf - t_ref[1]) / t_ref[1])
        if np.min(np.abs(ref.real)) > 1e-9 * sc:
            stable_ok &= mc.is_stable2x2(A) == bool(np.all(ref.real < 0.0))
    check(worst_well <= TOL, f"eig2x2 vs numpy.linalg.eigvals, {n_well} well-conditioned matrices",
          worst_well, TOL)
    check(worst_ill_ratio <= 1.0, f"eig2x2 vs numpy, {n_ill} ill-conditioned matrices (1e3 <= kappaV < 1e7): "
          "error / max(1e-10, 50 u kappaV)", worst_ill_ratio, 1.0)
    check(worst_def <= 1e-7, f"eig2x2 vs numpy, {n_def} (near-)defective matrices (kappaV >= 1e7; "
          "sqrt(u) sensitivity)", worst_def, 1e-7)
    check(worst_poly <= 1e-13, "eig2x2 roots satisfy lam^2 - tr lam + det = 0 (all matrices)", worst_poly, 1e-13)
    check(info_ok, "eig2x2 info holds tr, det, disc = tr^2 - 4 det", info_ok, True)
    check(order_ok, "eig2x2 ordering: slow first / +imag first, exact conjugates", order_ok, True)
    check(worst_resid <= 1e-12, "eigvec2x2 residual ||A v - lam v|| (all matrices)", worst_resid, 1e-12)
    check(worst_unit <= 1e-14, "eigvec2x2 columns have unit 2-norm", worst_unit, 1e-14)
    check(worst_align <= TOL, f"eigvec2x2 direction vs numpy.linalg.eig ({n_align} matrices with unique vectors)",
          worst_align, TOL)
    check(worst_recon <= TOL, f"diagonalize: P D P^-1 = A and P P^-1 = I ({n_recon} matrices, kappaV < 1e3)",
          worst_recon, TOL)
    check(defect_ok, "diagonalize raises DefectiveMatrixError exactly for the defective edge cases", defect_ok, True)
    check(worst_tau <= TOL, "time_constants vs -1/Re(numpy eigenvalues)", worst_tau, TOL)
    check(stable_ok, "is_stable2x2 (tr<0, det>0) agrees with sign of numpy eigenvalues", stable_ok, True)


def test_stability_random(rng: np.random.Generator) -> None:
    """is_stable2x2 on 2000 random (stable AND unstable) matrices.

    Course topic: Stability
    """
    bad = n_stable = 0
    for _ in range(2000):
        A = rng.uniform(-2.0, 2.0, size=(2, 2))
        ref = bool(np.all(np.linalg.eigvals(A).real < 0.0))
        n_stable += ref
        bad += mc.is_stable2x2(A) != ref
    check(bad == 0, f"is_stable2x2 vs numpy on 2000 random matrices ({n_stable} stable)", bad, 0)


def test_sympy_exact() -> None:
    """Exact (rational arithmetic) eigenvalues from sympy for three matrices.

    Course topic: Eigenvalues
    """
    worst = 0.0
    for key in ("anchor idle", "anchor mid", "anchor cruise", "anchor idle flipped", "complex pair -1+-5i"):
        A = EDGE[key]
        S = sp.Matrix(2, 2, [sp.Rational(str(v)) for v in A.ravel()])
        lam_sym = sp.symbols("lam")
        roots = sp.solve(sp.expand((S - lam_sym * sp.eye(2)).det()), lam_sym)
        exact = np.array([complex(sp.N(r, 30)) for r in roots])
        lam, _ = mc.eig2x2(A)
        worst = max(worst, max(np.min(np.abs(exact - z)) for z in lam))
    check(worst <= 1e-14, "eig2x2 vs exact sympy roots of the characteristic polynomial (5 matrices)", worst, 1e-14)


# ---------------------------------------------------------------------------
# 2. Singular values, norm, condition number
# ---------------------------------------------------------------------------
def test_norms(rng: np.random.Generator, mats: list[np.ndarray]) -> None:
    """kappa2 / norm2 / singular_values_2x2 / inv2x2 / bauer_fike_bound vs numpy.

    Course topic: Matrix norms and conditioning
    """
    worst_k = worst_n = worst_s = worst_inv = worst_bf = worst_kv = 0.0
    for i in range(600):
        V = rng.standard_normal((2, 2))
        if i % 2:
            V = V + 1j * rng.standard_normal((2, 2))
        k_ref = np.linalg.cond(V, 2)
        s_ref = np.linalg.svd(V, compute_uv=False)
        smax, smin = mc.singular_values_2x2(V)
        worst_k = max(worst_k, abs(mc.kappa2(V) - k_ref) / k_ref / max(1.0, 1e-3 * k_ref))
        worst_n = max(worst_n, abs(mc.norm2(V) - s_ref[0]) / s_ref[0])
        worst_s = max(worst_s, abs(smax - s_ref[0]) / s_ref[0], abs(smin - s_ref[1]) / s_ref[0])
        worst_inv = max(worst_inv, np.max(np.abs(mc.inv2x2(V) - np.linalg.inv(V))) / np.max(np.abs(np.linalg.inv(V)))
                        / max(1.0, 1e-3 * k_ref))
        E = rng.standard_normal((2, 2)) * 1e-3
        ref = k_ref * np.linalg.norm(E, 2)
        worst_bf = max(worst_bf, abs(mc.bauer_fike_bound(V, E) - ref) / ref / max(1.0, 1e-3 * k_ref))
    n_kv = 0
    for A in mats:                                  # kappa of the OWN eigenvector matrices
        lam, _ = mc.eig2x2(A)
        V = mc.eigvec2x2(A, lam)
        k = mc.kappa2(V)
        if k < 1e3:
            worst_kv = max(worst_kv, abs(k - np.linalg.cond(V, 2)) / k)
            n_kv += 1
    check(worst_k <= TOL, "kappa2 vs numpy.linalg.cond, 600 random real/complex 2x2 (rel., scaled by "
          "max(1, kappa/1e3))", worst_k, TOL)
    check(worst_n <= 1e-13, "norm2 vs numpy.linalg.norm(.,2), 600 matrices", worst_n, 1e-13)
    check(worst_s <= 1e-13, "singular_values_2x2 vs numpy.linalg.svd, 600 matrices", worst_s, 1e-13)
    check(worst_inv <= TOL, "inv2x2 vs numpy.linalg.inv, 600 matrices", worst_inv, TOL)
    check(worst_bf <= TOL, "bauer_fike_bound vs numpy cond * norm, 600 cases", worst_bf, TOL)
    check(worst_kv <= TOL, f"kappa2 of own eigenvector matrices vs numpy cond ({n_kv} matrices)", worst_kv, TOL)
    sing = mc.kappa2(np.array([[1.0, 2.0], [2.0, 4.0]]))
    check(np.isinf(sing), "kappa2 of a singular matrix is inf", sing, "inf")
    b = rng.standard_normal((1000, 2, 2))
    worst_b = float(np.max(np.abs(mc.norm2_batch(b) - np.linalg.norm(b, 2, axis=(1, 2)))))
    check(worst_b <= 1e-13, "norm2_batch vs numpy, 1000 matrices", worst_b, 1e-13)


# ---------------------------------------------------------------------------
# 3. Matrix exponential, step response, steady gain
# ---------------------------------------------------------------------------
def test_expm_and_ode(rng: np.random.Generator, mats: list[np.ndarray], names: list[str]) -> None:  # noqa: C901
    """expm_diag / expm_closed_form vs scipy.linalg.expm; step_response vs solve_ivp.

    Course topic: Linear ODE systems
    """
    times = np.array([0.0, 0.05, 0.5, 2.0, 6.0])
    worst_e = worst_c = 0.0
    n_fallback = 0
    for A, name in zip(mats, names):
        own = mc.expm_diag(A, times)
        closed = mc.expm_closed_form(A, times)
        lam, _ = mc.eig2x2(A)
        n_fallback += mc.kappa2(mc.eigvec2x2(A, lam)) > mc.EXPM_KAPPA_SWITCH
        for k, t in enumerate(times):
            ref = scipy.linalg.expm(A * t)
            sc = max(1.0, float(np.max(np.abs(ref))))
            worst_e = max(worst_e, float(np.max(np.abs(own[k] - ref))) / sc)
            worst_c = max(worst_c, float(np.max(np.abs(closed[k] - ref))) / sc)
    check(worst_e <= TOL, f"expm_diag vs scipy.linalg.expm, {len(mats)} matrices x 5 times "
          f"({n_fallback} used the defective/ill-conditioned fallback)", worst_e, TOL)
    check(worst_c <= TOL, f"expm_closed_form vs scipy.linalg.expm, {len(mats)} matrices x 5 times", worst_c, TOL)
    one = mc.expm_diag(EDGE["anchor cruise"], 0.7)
    check(one.shape == (2, 2) and np.allclose(one, scipy.linalg.expm(EDGE["anchor cruise"] * 0.7), atol=1e-14),
          "expm_diag with scalar t returns a 2x2 array", str(one.shape), "(2, 2)")

    # step response: (a) exact reference from an augmented matrix exponential,
    #                (b) numerical integration of the ODE with solve_ivp
    worst_aug = worst_ivp = worst_gain = worst_limit = 0.0
    n_done = n_ivp = 0
    for A, name in zip(mats, names):
        if not (A[0, 0] + A[1, 1] < 0.0 and np.linalg.det(A) > 0.0):
            continue                                 # step response test: stable matrices only
        B = rng.uniform(-1.0, 1.0, size=(2, 2))
        du = rng.uniform(-1.0, 1.0, size=2)
        lam = np.linalg.eigvals(A)
        t_end = 3.0 / np.min(np.abs(lam.real))
        t = np.linspace(0.0, t_end, 9)
        own = mc.step_response(A, B, du, t)
        g = B @ du
        ss_ref = -np.linalg.solve(A, g)
        sc = max(1.0, float(np.max(np.abs(ss_ref)))) * max(1.0, 1e-3 * np.linalg.cond(A))
        aug = np.zeros((3, 3))
        aug[:2, :2], aug[:2, 2] = A, g
        ref = np.array([scipy.linalg.expm(aug * tk)[:2, 2] for tk in t])
        worst_aug = max(worst_aug, float(np.max(np.abs(own - ref))) / sc)
        if np.max(np.abs(lam)) * t_end <= 2000.0:    # not too stiff for an explicit integrator
            xk, rows = np.zeros(2), [np.zeros(2)]
            for k in range(len(t) - 1):              # integrate exactly to each output time
                sol = solve_ivp(lambda _t, x: A @ x + g, (t[k], t[k + 1]), xk,
                                method="DOP853", rtol=1e-13, atol=1e-15)
                xk = sol.y[:, -1]
                rows.append(xk)
            worst_ivp = max(worst_ivp, float(np.max(np.abs(own - np.array(rows)))) / sc)
            n_ivp += 1
        worst_gain = max(worst_gain, float(np.max(np.abs(mc.steady_gain(A, B, du) - ss_ref))) / sc)
        far = mc.step_response(A, B, du, np.array([40.0 / np.min(np.abs(lam.real))]))[0]
        worst_limit = max(worst_limit, float(np.max(np.abs(far - ss_ref))) / sc)
        n_done += 1
    check(worst_aug <= TOL, f"step_response vs augmented scipy.linalg.expm (exact), {n_done} stable systems "
          "(scaled by max(1, cond(A)/1e3))", worst_aug, TOL)
    check(worst_ivp <= TOL, f"step_response vs scipy solve_ivp (DOP853, rtol 1e-13, stepped to each output "
          f"time), {n_ivp} systems", worst_ivp, TOL)
    check(worst_gain <= TOL, f"steady_gain vs numpy.linalg.solve, {n_done} systems", worst_gain, TOL)
    check(worst_limit <= TOL, "step_response(t -> 40 tau_slow) equals steady_gain", worst_limit, TOL)
    A = EDGE["anchor cruise"]
    v1 = mc.step_response(A, [1.2, 0.3], 1.0, [0.0, 1.0])
    v2 = mc.step_response(A, [[1.2], [0.3]], 1.0, [0.0, 1.0])
    v3 = mc.step_response(A, [[1.2, 0.0], [0.3, -0.023]], [1.0, 0.0], [0.0, 1.0])
    same = np.array_equal(v1, v2) and np.array_equal(v1, v3) and v1.shape == (2, 2)
    check(same, "step_response accepts B as (2,), (2,1), (2,m) with identical results", same, True)
    at0 = max(float(np.max(np.abs(mc.step_response(A, [1.2, 0.3], 1.0, [0.0])))) for A in mats
              if abs(np.linalg.det(A)) > 1e-12)
    check(at0 == 0.0, "step_response: dx(0) = 0 exactly (all non-singular test matrices)", at0, 0.0)


# ---------------------------------------------------------------------------
# 4. Gauss-Seidel
# ---------------------------------------------------------------------------
def test_gauss_seidel(rng: np.random.Generator) -> None:
    """gauss_seidel / gs_spectral_radius_2x2 / is_diag_dominant vs numpy / scipy.

    Course topic: Gauss-Seidel
    """
    worst_x = worst_hist = worst_rho = worst_rate = 0.0
    dd_ok = conv_ok = True
    n_sys = 0
    for trial in range(120):
        n = 2 + trial % 5                            # sizes 2..6
        A = rng.uniform(-1.0, 1.0, size=(n, n))
        A[np.arange(n), np.arange(n)] = (np.sum(np.abs(A), axis=1) + rng.uniform(0.1, 1.0, n)) \
            * rng.choice([-1.0, 1.0], n)             # make it strictly diagonally dominant
        b = rng.uniform(-2.0, 2.0, size=n)
        x0 = rng.uniform(-1.0, 1.0, size=n)
        x, hist, info = mc.gauss_seidel(A, b, x0=x0, tol=1e-13, max_iter=500)
        ref = np.linalg.solve(A, b)
        worst_x = max(worst_x, float(np.max(np.abs(x - ref))) / max(1.0, float(np.max(np.abs(ref)))))
        conv_ok &= info["converged"] and len(hist) == info["iters"] + 1 and np.array_equal(hist[0], x0)
        # matrix form of the same iteration: x_{k+1} = (D+L)^-1 (b - U x_k)
        DL, U = np.tril(A), np.triu(A, 1)
        xk = x0.copy()
        for k in range(1, min(6, len(hist))):
            xk = scipy.linalg.solve_triangular(DL, b - U @ xk, lower=True)
            worst_hist = max(worst_hist, float(np.max(np.abs(hist[k] - xk))))
        dd_ok &= mc.is_diag_dominant(A)
        dd_ok &= not mc.is_diag_dominant(A - np.diag(np.diag(A)) + 1e-3 * np.eye(n))
        if n == 2:
            rho_ref = float(np.max(np.abs(np.linalg.eigvals(-np.linalg.solve(DL, U)))))
            worst_rho = max(worst_rho, abs(mc.gs_spectral_radius_2x2(A) - rho_ref))
            e = [float(np.max(np.abs(h - ref))) for h in hist]
            if e[2] > 1e-9 and e[1] > 0.0:           # observed contraction per sweep
                worst_rate = max(worst_rate, abs(e[2] / e[1] - rho_ref))
        n_sys += 1
    check(worst_x <= TOL, f"gauss_seidel solution vs numpy.linalg.solve, {n_sys} diag-dominant systems n=2..6",
          worst_x, TOL)
    check(worst_hist <= 1e-13, "gauss_seidel iterates 1..5 vs matrix form (D+L)^-1 (b - U x) [scipy]",
          worst_hist, 1e-13)
    check(conv_ok, "gauss_seidel info/history bookkeeping (history[0] = x0, len = iters + 1)", conv_ok, True)
    check(worst_rho <= 1e-13, "gs_spectral_radius_2x2 vs numpy eigvals of -(D+L)^-1 U", worst_rho, 1e-13)
    check(worst_rate <= 1e-6, "observed 2x2 error ratio per sweep equals the spectral radius", worst_rate, 1e-6)
    check(dd_ok, "is_diag_dominant true for dominant, false for non-dominant matrices", dd_ok, True)
    _, hist, info = mc.gauss_seidel([[1.0, 3.0], [4.0, 1.0]], [1.0, 1.0], max_iter=50)
    check(not info["converged"] and mc.gs_spectral_radius_2x2([[1.0, 3.0], [4.0, 1.0]]) > 1.0,
          "gauss_seidel reports non-convergence when rho_GS > 1", info["converged"], False)


# ---------------------------------------------------------------------------
# 5. Finite differences, Richardson, complex step, optimal h
# ---------------------------------------------------------------------------
def make_test_function():
    """Analytic test function f: R^2 -> R^3 and its exact Jacobian (derived by sympy).

    f(x, y) = [ e^x sin y,  x^2 y + cos(x y),  x / (1 + y^2) ].

    Course topic: Jacobians and partial derivatives
    """
    x, y = sp.symbols("x y")
    exprs = [sp.exp(x) * sp.sin(y), x ** 2 * y + sp.cos(x * y), x / (1 + y ** 2)]
    jac = sp.lambdify((x, y), sp.Matrix(exprs).jacobian([x, y]), "numpy")

    def f(v):
        return np.array([np.exp(v[0]) * np.sin(v[1]), v[0] ** 2 * v[1] + np.cos(v[0] * v[1]),
                         v[0] / (1 + v[1] ** 2)])

    return f, (lambda v: np.array(jac(v[0], v[1]), dtype=float))


def slope(hs: np.ndarray, errs: np.ndarray) -> float:
    """Least-squares slope of log(error) against log(h) = observed order of accuracy.

    Course topic: Taylor series (truncation error)
    """
    return float(np.polyfit(np.log(hs), np.log(errs), 1)[0])


def test_finite_differences() -> None:
    """Orders of accuracy, Richardson error estimate, complex step, step rules.

    Course topic: Taylor series (truncation error)
    """
    f, jac = make_test_function()
    x0 = np.array([0.7, -1.3])
    J = jac(x0)
    hs = np.array([0.08, 0.04, 0.02, 0.01])
    err = {"forward": [], "central": [], "rich2": [], "rich3": []}
    est_ok = True
    for h in hs:
        err["forward"].append(np.max(np.abs(mc.fd_jacobian(f, x0, h, "forward", rel=False) - J)))
        err["central"].append(np.max(np.abs(mc.fd_jacobian(f, x0, h, "central", rel=False) - J)))
        J2, e2 = mc.richardson_jacobian(f, x0, h, levels=2, rel=False)
        J3, e3 = mc.richardson_jacobian(f, x0, 4 * h, levels=3, rel=False)
        err["rich2"].append(np.max(np.abs(J2 - J)))
        err["rich3"].append(np.max(np.abs(J3 - J)))
        # 1e-13 = rounding floor (one entry of J is exactly linear: its error is pure rounding)
        est_ok &= bool(np.all(np.abs(J2 - J) <= e2 + 1e-13)) and bool(np.all(np.abs(J3 - J) <= e3 + 1e-13))
    for key, order, tol in (("forward", 1, 0.1), ("central", 2, 0.1), ("rich2", 4, 0.2), ("rich3", 6, 0.4)):
        s = slope(hs, np.array(err[key]))
        label = {"forward": "fd_jacobian forward", "central": "fd_jacobian central",
                 "rich2": "richardson_jacobian levels=2", "rich3": "richardson_jacobian levels=3"}[key]
        check(abs(s - order) <= tol, f"{label}: observed order of accuracy ~ h^{order}", s, f"{order} +/- {tol}")
    check(est_ok, "richardson err_est is an upper bound of the true error (truncation regime, "
          "1e-13 rounding floor)", est_ok, True)
    Jr, er = mc.richardson_jacobian(f, x0, 1e-3, levels=2)
    e_r = float(np.max(np.abs(Jr - J)))
    check(e_r <= TOL and e_r <= float(np.max(er)), "richardson_jacobian (h=1e-3 relative, levels=2) vs analytic "
          f"Jacobian (own err_est {float(np.max(er)):.1e})", e_r, TOL)
    Jc = mc.complex_step_jacobian(f, x0)
    e_cs = float(np.max(np.abs(Jc - J)))
    check(e_cs <= 5e-15, "complex_step_jacobian (h=1e-30) vs analytic Jacobian", e_cs, 5e-15)
    e_fd_best = min(float(np.max(np.abs(mc.fd_jacobian(f, x0, 10.0 ** p, "central") - J))) for p in range(-9, -2))
    check(e_cs < e_fd_best, "complex step beats the best central difference of a sweep", e_cs, e_fd_best)

    # relative-step rule: record which points the routine evaluates
    seen = []
    mc.fd_jacobian(lambda v: (seen.append(v.copy()), v)[1], np.array([200.0, -0.5, 0.0]), 1e-3, "forward")
    steps = [seen[1][0] - 200.0, seen[2][1] + 0.5, seen[3][2]]
    ok = np.allclose(steps, [0.2, 5e-4, 1e-3], rtol=1e-12)
    check(ok, "fd_jacobian relative steps = h*|x0_i| (and h where x0_i = 0)", str(np.round(steps, 12)), "[0.2, 5e-4, 1e-3]")
    ok = np.allclose(mc.fd_steps([200.0, -0.5, 0.0], 1e-3, rel=True, floor=1.0), [0.2, 1e-3, 1e-3]) and \
        np.allclose(mc.fd_steps([200.0, -0.5, 0.0], 1e-3, rel=False), 1e-3)
    check(ok, "fd_steps: floor and absolute-step options", ok, True)
    A = np.array([[1.0, -2.0, 0.5], [3.0, 0.25, -1.0]])        # linear map: every scheme is exact
    e_lin = max(float(np.max(np.abs(mc.fd_jacobian(lambda v: A @ v, [1.0, 2.0, -3.0], 1e-2, s) - A)))
                for s in ("forward", "central"))
    check(e_lin <= 1e-12, "fd_jacobian shape (m, n) and exactness on a linear map R^3 -> R^2", e_lin, 1e-12)


def test_optimal_h() -> None:
    """optimal_h_forward / optimal_h_central vs an empirical step sweep on f = exp.

    Test function f(x) = e^x near x = 1: f = f' = f'' = f''' = e^x, so M2 = M3 = e
    and the absolute rounding noise of one evaluation is about u * |f| (u = 2.2e-16).
    Rounding error is erratic, so the empirical error curve is the root-mean-square
    over 400 nearby points x in [0.9, 1.1].

    Course topic: Taylor series (truncation error)
    """
    xs = np.linspace(0.9, 1.1, 400)
    hgrid = 10.0 ** np.linspace(-12.0, -1.0, 111)              # 10 steps per decade

    def rms_error(h: float, scheme: str) -> float:
        e = [mc.fd_jacobian(lambda v: np.exp(v), [x], h, scheme, rel=False)[0, 0] - np.exp(x) for x in xs]
        return float(np.sqrt(np.mean(np.square(e))))

    fval = float(np.exp(1.0))
    for scheme, h_pred in (("forward", mc.optimal_h_forward(EPS, fval, scale=fval)),
                           ("central", mc.optimal_h_central(EPS, fval, scale=fval))):
        errs = np.array([rms_error(h, scheme) for h in hgrid])
        h_emp = float(hgrid[int(np.argmin(errs))])
        e_min = float(np.min(errs))
        e_at_pred = rms_error(h_pred, scheme)
        decades = abs(np.log10(h_emp / h_pred))
        check(decades <= 0.5, f"optimal_h_{scheme}: predicted h* = {h_pred:.2e} vs empirical best "
              f"h = {h_emp:.2e} (distance in decades)", float(decades), 0.5)
        check(e_at_pred <= 3.0 * e_min, f"optimal_h_{scheme}: error at predicted h* within 3x of the sweep minimum",
              e_at_pred, 3.0 * e_min)
        # slopes of the two branches of the V-shaped error curve
        lo = hgrid < h_pred / 30.0
        hi = (hgrid > h_pred * 30.0) & (hgrid < 1e-1)
        s_lo, s_hi = slope(hgrid[lo], errs[lo]), slope(hgrid[hi], errs[hi])
        order = 1 if scheme == "forward" else 2
        check(abs(s_lo + 1.0) <= 0.15 and abs(s_hi - order) <= 0.15,
              f"{scheme} error curve: rounding branch ~ 1/h, truncation branch ~ h^{order}",
              f"{s_lo:.3f}, {s_hi:.3f}", f"-1 and {order} (+/- 0.15)")
    f1 = mc.optimal_h_forward(1e-16, 4.0)
    c1 = mc.optimal_h_central(1e-15, 3.0)
    check(abs(f1 - 1e-8) <= 1e-22 and abs(c1 - 1e-5) <= 1e-19 and np.isinf(mc.optimal_h_forward(1e-16, 0.0)),
          "optimal-h formulas: 2 sqrt(eps/M2) and (3 eps/M3)^(1/3) on hand values", f"{f1:.3e}, {c1:.3e}",
          "1e-8, 1e-5")


# ---------------------------------------------------------------------------
# 6. Bauer-Fike and random perturbations
# ---------------------------------------------------------------------------
def test_bauer_fike(rng: np.random.Generator) -> None:
    """Bauer-Fike inequality on 5000 random cases; batch routine; perturbation norms.

    Course topic: Matrix norms and conditioning
    """
    n_cases = 5000
    violations = 0
    worst_ratio = 0.0
    worst_vs_np = worst_batch = 0.0
    n_complex = n_flip = 0
    for k in range(n_cases):
        A = rng.uniform(-2.0, 2.0, size=(2, 2))
        size_e = 10.0 ** rng.uniform(-6.0, -0.5)
        E = mc.random_perturbations(rng, 1, size_e)[0]
        lam, _ = mc.eig2x2(A)
        V = mc.eigvec2x2(A, lam)
        bound = mc.bauer_fike_bound(V, E)
        shift = mc.eig_shift(A, E)
        ratio = shift / bound
        worst_ratio = max(worst_ratio, ratio)
        violations += shift > bound * (1.0 + 1e-9) + 1e-13
        n_complex += lam[0].imag != 0.0
        n_flip += (lam[0].imag != 0.0) != (mc.eig2x2(A + E)[0][0].imag != 0.0)
        if k < 1000:                                 # independent numpy evaluation of the shift
            w, mu = np.linalg.eigvals(A), np.linalg.eigvals(A + E)
            ref = max(min(abs(m - w[0]), abs(m - w[1])) for m in mu)
            kap = mc.kappa2(V)
            worst_vs_np = max(worst_vs_np, abs(shift - ref) / max(1.0, 1e-3 * kap))
            worst_batch = max(worst_batch, abs(mc.eig_shift_batch(A, E[None])[0] - shift))
    check(violations == 0, f"Bauer-Fike: eig_shift <= kappa2(V) ||E||_2 in {n_cases} random cases "
          f"({n_complex} complex pairs, {n_flip} real<->complex flips)", violations, 0)
    check(worst_ratio <= 1.0 + 1e-9, "Bauer-Fike: largest shift / bound over all cases", worst_ratio, 1.0)
    check(worst_vs_np <= TOL, "eig_shift vs numpy.linalg.eigvals evaluation, 1000 cases (scaled by "
          "max(1, kappa/1e3))", worst_vs_np, TOL)
    check(worst_batch <= 1e-15, "eig_shift_batch equals eig_shift case by case", worst_batch, 1e-15)

    # random_perturbations: exact norm, shape, reproducibility
    worst_norm = 0.0
    for target in (1e-8, 1e-3, 1.0, 37.5):
        Es = mc.random_perturbations(np.random.default_rng(BASE_SEED), 4000, target)
        worst_norm = max(worst_norm, float(np.max(np.abs(np.linalg.norm(Es, 2, axis=(1, 2)) / target - 1.0))))
    check(worst_norm <= 4.0 * EPS, "random_perturbations: ||E||_2 == norm2 (numpy 2-norm, relative deviation)",
          worst_norm, 4.0 * EPS)
    E1 = mc.random_perturbations(np.random.default_rng(BASE_SEED), 50, 1e-3)
    E2 = mc.random_perturbations(np.random.default_rng(BASE_SEED), 50, 1e-3)
    E3 = mc.random_perturbations(np.random.default_rng(BASE_SEED + 1), 50, 1e-3)
    ok = E1.shape == (50, 2, 2) and np.array_equal(E1, E2) and not np.array_equal(E1, E3)
    check(ok, "random_perturbations: shape (n,2,2), same seed -> same matrices, new seed -> new matrices", ok, True)

    # batch eigenvalues vs loop, and speed: 20,000 samples x 20 operating points
    As = rng.uniform(-2.0, 2.0, size=(3000, 2, 2))
    lam_b = mc.eig2x2_batch(As)
    lam_l = np.array([mc.eig2x2(A)[0] for A in As])
    worst_eb = float(np.max(np.abs(lam_b - lam_l)))
    check(worst_eb <= 1e-15, "eig2x2_batch equals eig2x2 on 3000 random matrices (same ordering)", worst_eb, 1e-15)
    points = random_stable(rng, 20)
    Es = mc.random_perturbations(rng, 20000, 1e-3)
    t0 = time.perf_counter()
    worst = [float(np.max(mc.eig_shift_batch(A, Es))) for A in points]
    dt = time.perf_counter() - t0
    check(dt < 5.0 and len(worst) == 20, "eig_shift_batch speed: 20,000 samples x 20 operating points [seconds]",
          round(dt, 3), 5.0)
    ok = all(w <= mc.kappa2(mc.eigvec2x2(A, mc.eig2x2(A)[0])) * 1e-3 * (1 + 1e-9) for A, w in zip(points, worst))
    check(ok, "Bauer-Fike holds for the worst of 20,000 samples at each of 20 random stable points", ok, True)


# ---------------------------------------------------------------------------
# 7. Documentation rule
# ---------------------------------------------------------------------------
def test_docstrings() -> None:
    """Every public function of mathcore ends its docstring with `Course topic: ...`.

    Course topic: (none - test harness)
    """
    missing = []
    for name in mc.__all__:
        obj = getattr(mc, name)
        if not (inspect.isfunction(obj) or inspect.isclass(obj)):
            continue
        doc = (inspect.getdoc(obj) or "").strip().splitlines()
        if not doc or not doc[-1].startswith("Course topic:"):
            missing.append(name)
    check(not missing, "every mathcore function docstring ends with a 'Course topic:' line",
          ", ".join(missing) or "none missing", "none missing")
    required = ["eig2x2", "eigvec2x2", "diagonalize", "kappa2", "is_stable2x2", "time_constants", "expm_diag",
                "step_response", "steady_gain", "gauss_seidel", "gs_spectral_radius_2x2", "is_diag_dominant",
                "fd_jacobian", "richardson_jacobian", "complex_step_jacobian", "optimal_h_forward",
                "optimal_h_central", "bauer_fike_bound", "random_perturbations", "eig_shift", "eig_shift_batch"]
    absent = [n for n in required if not callable(getattr(mc, n, None))]
    check(not absent, "all CONTRACT section 5 functions exist", ", ".join(absent) or "all present", "all present")


def main() -> int:
    """Run every test group; return the process exit code.

    Course topic: (none - test harness)
    """
    rng = np.random.default_rng(BASE_SEED)
    stable = random_stable(rng, 240)
    mats = stable + list(EDGE.values())
    names = [f"random stable {i}" for i in range(len(stable))] + list(EDGE.keys())
    print(f"test_mathcore: {len(stable)} random stable matrices + {len(EDGE)} edge cases, seed {BASE_SEED}")
    with np.errstate(over="ignore", invalid="ignore"):
        test_eigen(mats, names)
        test_stability_random(rng)
        test_sympy_exact()
        test_norms(rng, mats)
        test_expm_and_ode(rng, mats, names)
        test_gauss_seidel(rng)
        test_finite_differences()
        test_optimal_h()
        test_bauer_fike(rng)
        test_docstrings()
    n_fail = sum(1 for ok, _ in RESULTS if not ok)
    print(f"test_mathcore: {len(RESULTS) - n_fail} PASS, {n_fail} FAIL")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
