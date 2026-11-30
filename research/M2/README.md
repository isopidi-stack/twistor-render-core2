# twistor-render-core2 M2 — Projective transformation and incidence factorization

Exploratory successor to M1. Run `OPENBLAS_NUM_THREADS=1 python experiment.py` with NumPy, SciPy and Pillow. Seed 42. The original Argon and Gate 9J.1 are outside this experiment.

## Mathematics
For X=[[z,x-iy],[x+iy,-z]], pi=(a,b), omega=iX_camera pi, the determinant det(pi,omega-iX pi) equals a omega_1-b omega_0-i(a²-b²)x+(a²+b²)y+2iabz. Divide coefficients by |a|²+|b|² before evaluating; squared magnitude is homogeneous-scale invariant. The scene uses M1's 240 Gaussian point sources, 112x112 pixels, camera anchor and forward mask. No triangles or raster Z-buffer. This is additive intensity, not full radiative transfer or opaque visibility. The factorization is exact algebraically; measured floating-point residuals are not rigorous enclosures.

J=[[0,I],[I,0]]. Generate 32 seeded matrices M=exp(.15 L), L=[[A,iB],[iC,-A†]], B,C Hermitian and Im tr A=0. L†J+JL=0 and tr L=0. Test determinant, metric, Hermitian event transformation X'=(AX-iB)(iCX+D)^-1 (blocks now of M), incidence, nullness, symmetric-square equivariance, recovery and rejection of perturbed rank-one image states. Tests are bounded samples, not exhaustive group coverage or a production lift validator. The redundant symmetric 4x4 tensor represents ten homogeneous coordinates. No general physical image invariance under conformal transformations with a fixed detector is asserted.

## Dual observation
Separate quadratic observer (not the Gaussian image): sum_j w_j |F P_j|² = F M F†, M=sum_j w_j P_j P_j^T, with w_j=1/(1+distance_j²) for the fixed camera. Direct and moment-contracted values agree within measured tolerance. There is no forward gate in this quadratic test. Counts compare source-pixel terms against dense moment contraction entries and construction entries, not equivalent FLOPs or measured speedup. Higher-order Gaussian approximation, changing visibility, camera-dependent weights, conditioning, cost of rebuilding moments, and Robinson/Villarceau transport remain open.

## Timing and scope
Five repetitions after warmup, same process, single-thread BLAS, excludes common setup and images, includes evaluation and concatenation. Factorized coefficients precomputed outside timing; Cartesian camera offsets and direct event matrices also precomputed. 291 aggregate assertions, not 291 independent scenes. No independent audit, production integration or GitHub publication. M1 archive unchanged. Next: native Robinson transport and harmonic moment observers, including error bounds and negative examples.
