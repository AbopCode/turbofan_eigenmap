# objectives_trace.md (generated) - report objectives O1-O5 -> evidence

| Objective | Promise | Evidence (outputs/) | Key number | Status |
|---|---|---|---|---|
| O1 | Derive the linearized model at >= 3 operating points | tables/operating_points.csv (A, B at 18 points + 2 anchors); equations.tex (Taylor expansion, Jacobians) | 18 operating points, reference Jacobian self-consistent (see checks in layer1_opmap.json) | ✓ met (all checks pass) |
| O2 | Eigenvalues, eigenvectors, tau and stability vs operating point | figures/eigen_map_complex_plane, tau_vs_power, kappa_vs_power, mode_shapes_vs_power; tables/operating_points.csv, mode_shapes.csv | H1 verdict: supported | ✓ met (all checks pass) |
| O3 | Finite-difference eigenvalue error vs h and the optimal h | figures/fd_error_vs_h_*; tables/h_sweep_optima.csv | H3 verdict: not supported | ✓ met (all checks pass) |
| O4 | Eigenvalue / tau shift vs efficiency loss | figures/degradation_tau_*, degradation_performance_*; tables/degradation.csv | H4 verdict: mixed | ✓ met (all checks pass) |
| O5 | New steady state after a small fuel step via Gauss-Seidel, converged and matching the direct solution | figures/gauss_seidel_convergence; tables/gauss_seidel_iterations.csv | max rel. difference GS vs direct = 9.9e-15 over 20 points | ✓ met (all checks pass) |

Status is computed from the PASS/FAIL checks stored in each module's JSON; a ✓ is never written by hand.
