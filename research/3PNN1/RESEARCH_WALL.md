# 3PNN1 research wall

## Governing pause checkpoint — 2026-12-06

**Mug11 completed within exploratory scope; Mug12 paused, not started.** Main research restart: [RESUME_MUG12.md](RESUME_MUG12.md). All earlier checkpoints below are historical; the RGB-D export is complete. 12-view real mug: outer-hull IoU84.07%; 63.85% positive depth support, only10.78% single narrow saved interval; local relational packing and winding results retained. Separate KAN–SKA proposal only. No certification changes.


Current status: THEORY_CHECKPOINT_PUBLISHED / RGBD_TRAINING_EXPORT_PENDING / INTEGRATION_OPEN.

- NN01: 50 rays, 80 edges, 25 supplied event correspondences; no unknown-link discovery.
- NN02: 1M rays, rank≤4 pairing factors 64 MB vs hypothetical dense 16 TB; local binary64 median 13.31 ms; slit rank 4→256; CP rank 2^L yet compact topology. No general runtime claim. 
- NN03: 262144 rays; exact reciprocal dependency cancellation at 192 fractional bits; naive boxing ~1.88e40 vs grid unit ~1.59e-58 at 256 reflections; specialized range solver 6.36× faster than hierarchical blocks. Separate algebraic pairing and physical radiance.
- NN04: midpoint convolution on regular grid, FFT ~5.1× faster than blocks at 8192 rays (numerical only); width-2 ladder, 128 layers, 4-entry intermediates, 5082 counted reads. Contractive two-port feedback. K=16 chunk control achieves target for tested models, not universal. 16/16 exact held-out synthetic handle samples; missing remains unresolved.
- NN05: fixed-rotation halfspace reference, 8/8 synthetic training and held-out; 16× uncertainty → ~4310× median box volume with same hit rate; 8 feasible triples for two close samples, six alternatives retained. Pairwise consistency ≠ joint.
- Mug01: actual 1844-frame recording, 5 training views, 2 developmental withheld views, 345600 target rays, 82.11% mean silhouette IoU, per-view 81.18/83.03%, common-mask PSNR 19.65/23.91 dB, median axial ambiguity 57.87/67.14 mm. 128 exact nominal clipping spot checks, max endpoint discrepancy 2.78e-15 m (not physical accuracy). RGB-only, no measured depth, no actual interior recovered; manual silhouettes, appearance artifacts, spatial homogeneous clipping not fully intrinsic.
- Mug02: 2895 checks (2880 exact residual checks); actual nominal rotations, synthetic local observations, Cayley remainder and shared Farkas certificate b^T y=-499367/200000000; outer feasible ≠ rigid feasible (0.1 micrometre mismatch control). No real pose correction discovered.
- NEXT: decoded RGB-D export, conditional shared-pose crop sensitivity, physical witness search, held-out readout. No arbitrary thresholds labeled calibrated. Preserve flying pixels, ambiguity, private input, existing histories and negative results. No Git changes outside Core2 research publication; no formal certification changes.

Historical counts are not rerun or independently audited. The complete original archive set is local, with SHA256 and member counts listed separately. 
