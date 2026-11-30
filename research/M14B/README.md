# M14-B: extended camera and Lorentz fidelity laboratory

Preserves M14 scene function and source data, not a certified implementation. Research objective is mathematical fidelity and information custody, not speed. Original M14 source copies are retained unchanged (render.py, vtk_compare.py). No Git or original Argon modifications.

## Reproduction (Windows PowerShell or Linux Python)
Create a fresh directory and virtual environment, install requirements.txt, then run:

```
python extended.py --size 384 --frames 48 --out orbit
python extended.py --size 768 --frames 3 --stills --out high
python extended.py --size 256 --frames 24 --kind boost --out aberration
python lorentz.py
python scaling.py
python general_boost.py
python conventional.py
```
The VTK comparison needs a functioning offscreen OpenGL context. Tested in Linux only. To generate a larger orbit on the workstation: `python extended.py --size 1024 --frames 120 --out orbit_1024`. That workload has not been run. It writes ~3 GB of float64 radiance plus PNGs and GIFs; free disk and RAM matter. For images without GIF use --stills. Shared-palette GIFs are display previews; PNGs are 8-bit RGB. Use stored NPY binary64 RGB for numerical comparisons. Do not infer bitwise cross-platform reproducibility. The small package includes source, logs, JSON, and selected outputs; the full archive includes all NPY and PNG frames. Source geometry, camera generation and per-frame camera data are retained; individual camera twistors and source integrals are regenerable, not all independently stored. native_ray_sample.npz stores selected actual ray twistors, start, origin and radiance. Exact one-frame repeat from stored scene verified locally. M14 original full per-ray archive remains unchanged.

## Geometry and observation
48 continuous anisotropic Gaussian densities, additive emission only. Native null-twistor camera, then Euclidean decoding for analytical half-ray integration; this is not yet wholly intrinsic CP3 radiance algebra. Orbit: azimuth 0..2pi, elevation 15+33sin(azimuth) degrees, roll 24sin(2azimuth+0.2) degrees, distance 4.79+0.30cos(2azimuth). No triangles, Z-buffer or spatial voxel data in native renderer. Nested 128/384 centered charts agree bitwise on common rays; 768 2x2 averaging compares distinct observation functionals, not numerical precision loss. Camera resolution and arithmetic precision are independent. Matched analytical Cartesian reference shares the same integrator and input field and is not independent of all implementation errors. No new quadrature/MP radiance oracle in this increment. VTK comparison uses sampled volume, 8-bit framebuffer, identical camera poses and tone mapping; 12 matched views at 201^3, four at 321^3. Both grid spacing and ray step change, so separate effects are not isolated. The earlier M14 calibration was not repeated. No claim of unique optical fidelity or speed advantage against optimized conventional engines. Comparison.png columns: native, VTK 201, VTK 321, view 12.

## Lorentz geometry
Convention X=H(x)-tI, omega=iX pi, X'=A X A^dagger, pi'=A^-dagger pi, omega'=A omega. For A in SL(2,C), this preserves incidence and the indefinite twistor Hermitian form J with off-diagonal identity. For z boosts A=diag(exp(eta/2),exp(-eta/2)), the light-cone components transform by exp(-eta) and exp(eta). The initial implementation computes cosh-sinh, which suffers cancellation at high eta; scaling.py evaluates a stable diagonal formula and compares independent light-cone aberration. General-axis matrix implementation retains conditioning limitations. Absolute recovered start at very large transformed coordinates is distinct from relative projective error. The high-precision test uses 100-digit mpmath on the stored binary64 inputs, not more accurate original geometry. The small longitudinal change can be lost in a binary64 direction even when the underlying spinor is retained. A full radiative transfer under Lorentz boosts is not implemented. The aberration GIF maps a fixed rest-frame detector grid by inverse boost on spinor directions at an unchanged camera event and renders the static rest-frame emission field. No Doppler, frequency shifts, relativistic radiance transformation, or moving medium; its matched Cartesian evaluator uses the same transformed directions. The separate aberration test checks the direction formula against four-vector expressions. Boost rapidities beyond physically practical values are stress tests, not speed claims.

## Integrity
SHA256SUMS.txt covers the selected archive's files. Verify with sha256sum -c SHA256SUMS.txt or equivalent. Results are floating-point experiments, not certified enclosures. Historical project certification unchanged.
