# PAOHA Mug 01 — actual capture, RGB-only native ray / shared visual-cone readout

**Status: REAL_CAPTURE_RGB_ONLY_EXPLORATORY; NN05_RGBD_PHYSICAL_FEASIBILITY_BLOCKED.**

This is a first real-capture diagnostic, not a completed physical reconstruction, independent audit, or the formal ARGON Gate 9J.1 project. It preserves the NN01–05 mathematical direction. No repository or previous archive mutations; no KAN. No calibrated physical uncertainty domain available. No general performance claim.

## Intake and boundary
- Input `2026-12-03--16-23-51 (1).r3d`: 129254475 bytes, SHA256 `0741b33fafcc0d2819724e974f0285b2fc466355ab5f5240fbd61e7d7fd96468`. Metadata SHA256 `9647cc0539d1e6ba2000d10154ee4112c6496449f89dbdeec94d233462bbfcfb`. ZIP contains 5535 members, 1844 per-frame poses/intrinsics/timestamps, 720x960 RGB and 192x256 native depth/confidence. Nominal 60 fps. ZIP inventory inspected, selected RGB/metadata bytes read successfully; no complete raw ZIP CRC scan claimed.
- LZFSE depth/confidence compression identified (`bvx2` header). No installed decoder; pip package resolution failed, direct downloads failed (network unavailable). No depth/confidence stream decoded. No fake depth or guessed physical error bounds. Previous user workstation had an isolated lzfse decoder according to historical adapter notes; current availability not independently verified.
- Training views 771,1127,1288,1499,1689 chosen from 18 prior training JPEGs inspected visually, covering high/low viewpoints and handle sides. Target frames 1351,1004 from historical evaluation set. Current run used target camera metadata only for prediction. Prediction outputs sealed before opening target JPEGs in this run. Same recording and historical evaluation IDs mean **pose-conditioned developmental holdout, not newly blind**, no OS-level isolation. Training and target images manually traced (no independent annotation audit). No mask optimized against target. Original recording remains external to this package.

## Mathematical representation
Camera convention inherited from historical Step22V: normalized xyzw camera-to-world rotation, right/up/back local axes, positive axial depth in -z, per-frame intrinsics scaled by 1/2 to integer-coordinate 360x480 readout. This is a nominal convention, not calibration/registration qualification. JPEGs resized bilinearly; traces approximate the object outline; body and handle outer/hole convexified separately. Model silhouette = body union (handle outer minus hole interior); training body includes mouth interior as foreground, so no hollow surface recovery. No 3D mesh, voxel grid, circle fit, fitted per-pixel surface, or depth samples used.

For each target detector coordinate form nominal world direction D, native unit Hopf generator n=D/||D|| with two charts for pi; H(n)pi=pi. Store omega=iH(b)pi at local acquisition origin b, local time 0. Recorded acquisition times (seconds) are kept separately in CAMERA_PLAN.json. Native-ray evaluation uses local time in length units c=1; experiment.py has an unused intermediate X/omega expression involving the raw timestamp, which is not used in predictions, checks or output. Native directions are recovered from pi and used for clipping. At P=b+sD, local event time s||D|| preserves omega. Binary64 direction parity max 6.1063e-16, sampled incidence max 3.3767e-16, null residual max 1.1103e-16 (units of represented components). 174 sampled incidence evaluations per target. Not exact physical lift.

A training silhouette imposes one set C_i of admissible spatial locations. With local coordinates (x,y,z), detector homogeneous triple (U,V,Q)=(fx*x-cx*z,-fy*y-cy*z,-z), require Q>=0 and linear oriented polygon edge forms. Along a target null ray each is affine in s. Intersect the resulting finite unions of axial intervals over all five views, with declared [0.05,2] m axial search domain. The same shared training cone constraints are reused for every query. This is a visual-cone/visual-hull-style feasible-region representation, **not** the general uncertain multi-view correspondence solver from NN05. It uses native spinors at input and reconstructed ray generators, but spatial homogeneous coordinates for constraints; not fully intrinsic Penrose throughout. The output arrays preserve hit native spinors, source pixel ID, first interval endpoint and far envelope; the latter is NOT a filled continuous interval when gaps exist. Exact per-ray union can be regenerated from retained polygons and pose metadata; complete branch ledger not serialized. Training masks and source RGB hashes are retained.

Appearance proxy: first admitted depth, training color sampled by maximal viewing-direction cosine among valid projected training masks, without proper self-occlusion/BRDF/illumination transfer; this can paint hollow-looking interiors without actually reconstructing them. There is background color contamination/striping and silhouette error. Image of depth proxy is normalized grayscale, not sensor depth or shading. No claim of accurate physical surface or radiance.

## Measurements
Two 360x480 detectors (345600 total rays). 33985 nominal feasible pixels in frame 1351 and 12754 in frame 1004. Clip application 0.2954 s and 0.2578 s respectively (single local CPU run; excludes lift, appearance, I/O, sensitivity, exact verification; not end-to-end throughput guarantee). Initial predict elapsed 2.3402 s incl source hash, training reads/resize, render, sensitivity passes, seal.

| Target | Manual mask IoU | Precision | Recall | Common-mask RGB PSNR | Median near-to-far envelope span | P90 span |
|---|---:|---:|---:|---:|---:|---:|
|1351|0.81185|0.86056|0.93482|19.651 dB|57.87 mm|89.64 mm|
|1004|0.83026|0.95766|0.86190|23.907 dB|67.14 mm|105.26 mm|

Manual target masks authored AFTER prediction seal. RGB metrics on common-mask pixels only, excludes missing/excess silhouettes and background, not all-image PSNR or independent photometric calibration. Broad admissible depth envelopes reveal fundamental underconstraint. Shape approximation not proof of correct hollow interior. Training annotation radial vertex offsets +/-2 half-resolution pixels are sensitivity controls only (not strict Minkowski offset, deterministic physical pixel bounds or calibration). 1351 hit count 32245 / 33985 / 35800; 1004 12140 / 12754 / 13359.

## Exact conditional spot check
`exact_spotcheck.py` independently constructs normalized rotation matrices from the represented binary64 quaternion values as exact rational numbers. Collects every linear edge root, checks point-in-convex inequalities on atomic intervals, intersects exact interval unions. No target JPEGs read. 64 sampled pixels per target (hit, miss, boundary) from frozen prediction masks, all 128 classifications agree; max endpoint discrepancy 2.776e-15 m. Full render binary64; no full-image interval certification. Native spinor checks numerical; exact spot check verifies nominal spatial clipping equivalent on sampled rays, not sensor uncertainty or actual material geometry. Exact sample interval lists retained. Source and output hashes documented in package. No additional verification counts inferred.

## Next step: unblock actual RGB-D input
`export_rgbd.py` is a training-only export utility pinned to this source hash. `--plan` was executed successfully on the supplied archive. Actual decompression code remains unexecuted here, because the decoder is unavailable. Run on workstation with an existing interpreter containing lzfse and NumPy, no install or repository changes needed:

```
python export_rgbd.py "2026-12-03--16-23-51 (1).r3d" --output mug_nn05_training.zip
```

Use absolute paths if necessary. Output contains only 5 training frames' original JPEG, compressed native depth/confidence, decoded .npy arrays, selected training + evaluation pose-only metadata and hashes, preserving invalid depth and confidence codes. No target JPEG/depth/confidence opened. Check output and upload it here, not the raw recording again. File hash mismatch fails; do not bypass if the local recording differs. For physical certification we additionally need documented calibration error domains and shared correlations. Without them, explicitly conditional sensitivity only. The next NN05 real-data step is **joint constrained native ray-family feasibility with shared calibration parameters**, compare point/depth against actual measurements, preserve ambiguity; use untouched separate target depth only after sealing predictions. Integrate LINKED_V2/M19/Shield/PAOHA gradually; no claim they are fully wired in this RGB-only reference.

Reproduction of RGB reference (in a fresh directory):
```
python experiment.py CAPTURE.r3d OUTPUT predict
# copy frozen TARGET_ANNOTATIONS.json into OUTPUT only after prediction
python experiment.py CAPTURE.r3d OUTPUT evaluate
python exact_spotcheck.py CAPTURE.r3d OUTPUT
```
Requires NumPy, SciPy, Pillow, OpenCV. Prediction seal contains elapsed times, so rerun report hash differs; mathematical/numerical parity across environments is not guaranteed. No claim of rerun byte parity. Keep target images outside prediction if performing a future genuinely blind test.
