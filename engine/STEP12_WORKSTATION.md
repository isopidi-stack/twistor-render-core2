# Step 12 workstation evidence — 2026-12-01

Owner supplied terminal log and complete report; controls and experiment reported passed at 6cc8474b13858154910db02319e0eaee6c815afc. The JSON transcription in STEP12_REPORTED.json preserves the reported fields (not a byte-identical copy). Independent arithmetic reconciliation completed. Local Python/container attempts to open uploaded NPZs failed; no independent binary hash or array-level replay performed. Original data, training evidence and prediction archives remain private. No engine code or historic executable changes.

## Controlled experiment

Pose-conditioned development holdout target180; six training frames 0,60,120,240,300,329. 19,200 stride4 rays. Radius 2mm, tolerance 4mm, smooth neighborhood range 4mm, cap4096. Identical support-ball evaluator; three source participation masks. All predictions saved before target measurements read per published source. Target pose/intrinsics provided from full sequence; no blind independent calibration.

Reported baseline SHA256 23b830732be956a9901d04fca119fb2d1e54d8dfcee6a47c97c11657b633cd2d matches Step11 prediction report exactly. Reported state counts and own-admitted metrics reproduce the Step11 baseline. This is reported digest parity, not independently verified binary identity.

## Evidence partition

1,843,200 original training samples: support only 938,005; conflict only 121,098; both support and conflict 225,422; neither 558,675. Total with conflict 346,520; total with support 1,163,427. No-conflict mask retains 1,496,680; strict support/no-conflict retains 938,005. All four categories are experimental labels, not physical truth. The 225,422 dual-label cases expose why a scalar confidence or an irreversible reject flag is insufficient. Source records remain unchanged.

## Results

Own admitted crop (12,456 valid rays):
- Baseline: 9,719 (78.02665%), median 7.54210mm, p90 54.47792mm, MAE .14870257, PSNR 13.88545dB.
- No conflict: 8,384 (67.30893%), median 2.97629mm, p90 10.07831mm, MAE .09410553, PSNR 18.24526dB.
- Supported/no conflict: 7,562 (60.70970%), median 2.77792mm, p90 8.57122mm, MAE .09984672, PSNR 17.28530dB.

Common admitted crop: 6,618 rays, 53.131% of original valid crop. On the SAME rays:
- Baseline median 6.80579mm, p90 55.67079mm, MAE .14488361, PSNR 14.06631dB.
- No conflict median 2.81707mm, p90 8.49554mm, MAE .09603695, PSNR 18.32267dB.
- Strict median 2.75818mm, p90 8.09934mm, MAE .10024050, PSNR 17.44116dB.

No-conflict common median improvement 2.4159x, p90 6.55294x, PSNR +4.25636dB, MSE ratio 2.66463x. Strict p90 improvement 6.87350x relative to baseline. Both improvements survive identical-ray comparison, but apply to this admitted subset only. Strict has slightly better depth but lower coverage and worse RGB metrics. No universally optimal policy established. No-conflict retains 1,335 fewer crop rays than baseline; strict retains 822 fewer than no-conflict (count differences, not asserted nested pixel sets). All state-count vectors sum to 19,200; none exceed candidate cap. The repeated state counts inside common metrics describe full query set, not common mask histogram.

The evidence supports the hypothesis that foreground conflicts contribute to erroneous nearer proxy intersections. It does not prove cause for each ray, correctness of every retained sample, calibrated visibility, or physical surface accuracy. This is an approximate support-ball model and conventional camera projection, not a new proof of twistor theory. No raster Z-buffer or splats used. The fixed radius interval is still not a physical uncertainty bound. No new certification scope.

## Step 13 continuation

Run the unchanged Step12 program with fixed parameters for each remaining target 0,60,120,240,300,329. Together with target180, this is a seven-fold pose-conditioned leave-one-view-out development evaluation. All frames previously used in research; NOT a fresh blind validation. Preserve per-fold predictions and evidence, own-admitted and common-admitted metrics; do not average percentiles as pooled percentiles. Compare whether the improvement persists, quantify variation across camera poses and coverage. Do not choose thresholds based on these scores and call the same capture independent validation. Later use genuinely fresh captures. Only after robustness evaluation investigate evidence-aware layered ray alternatives and local tangent-support models with explicit uncertainty, preserve every measurement and original residual. No source/math changes in this checkpoint.
