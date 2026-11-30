# twister-render-core2 — Argon research successor

2026-11-30. Independent exploratory project, not a promotion or certification of Argon.

Upstream: https://github.com/isopidi-stack/twistor-render-core/tree/f0f11adb8b08306b60fc103e3cf09de4b251d5be . Preserve upstream and its separate Gate 9J.1 locks. PAOHA v0.1–0.11 is inherited research, not production qualification.

## Governing architecture
- CP^3 projective twistors, with real null incidence and pi != 0 for ordinary finite Minkowski rays; non-null twistors and experimental CP^4 GPO are distinct.
- No triangle primitives, connectivity, tessellation, barycentric interpolation or raster Z-buffer in the new rendering path. Pixel sampling is not triangle rasterization. Visibility still requires correct physical ordering/transfer.
- Preserve homogeneous incidence, Robinson sheet state, screen-frame covariance, ray-circle correspondence, and analytic field integration. Do not equate a coordinate gauge with physical gauge or observer-null equivalence.
- Compose partial optical histories (T, domain, transfer, derivative); forward distributions and backward dual observers meet through invariant pairing. Use observer closure, harmonic generators and explicit residual bounds; never destroy potentially observable information.
- Keep corrected shear-free congruence separate from legacy visual baselines. No UNIQUANT dependency. Arithmetic follows geometry, not the reverse.

## First milestone
PAOHA v0.12: native projective incidence + Robinson dual transport. Build an independent Cartesian oracle, projective scale and camera frame tests, finite footprint counterexamples, harmonic transport and rendering comparison. Measure actual overhead; do not infer speedup from algebra alone. The first local test below checks only exact Gaussian-rational incidence and conformal dual transport; not a renderer or upstream source port.

## Read-only upstream inspection
Main tree: 108 entries, not truncated. renderer.py lines 226–245 sums spinorial Gaussian point weights with a forward mask. io.py lines 47–150 loads/exports vertices only, ignoring connectivity. bvh.py lines 110–161 uses point AABBs and finite Gaussian cutoff. palatial_gpo_ray_optics.py lines 620–716 uses analytic Gaussian expressions with a small-A approximation and moment-based multicolor transfer. render_v62_hopf_robinson_proof.py lines 65–140 generates Cartesian camera rays for a CP3 bundle evaluator. No triangle consumption in inspected rendering paths; not an exhaustive repository/dependency audit. No upstream modifications.

Run `python test_foundation.py` (stdlib only).
