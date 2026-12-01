# Step 13 — fixed-policy robustness check

Reuse ../STEP12/consistency_ablation.py without changes. Parameters remain radius 2mm, tolerance 4mm, smooth range 4mm, stride4, cap4096. Target 180 already executed; run the six remaining targets 0,60,120,240,300,329 with six other views for training in each fold. No all-view atlas; target measurements excluded until predictions saved. Supplied trajectory calibration may contain full-sequence information. All folds are development checks on one capture, not independent new scenes.

Primary analysis: per-target coverage and common-admitted median/p90 axial depth errors, RGB MAE/PSNR for all three policies. Report the fraction of folds improving and retain negative results. No pooling of per-fold quantiles. Common masks differ between folds; same-ray comparison only within each fold. Keep all training evidence and predictions privately. Do not tune radius, tolerance or smooth range during this run. No change to original data or core.

Run existing STEP12/selftest.py first in verified Python311. Use distinct fresh output directories per target. Check every process exit and report.json existence. Send report files for review. The original Step12 baseline and result files should be preserved separately, not overwritten.

Follow-up: after robustness test, test local continuous tangent support and explicit competing ray-intersection hypotheses rather than globally suppressing all conflicting points. Do not promote experimental labels into certified physical uncertainty.
