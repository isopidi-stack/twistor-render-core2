# Step 12 — training-view consistency ablation

Purpose: test whether the large Step11 depth error tail is related to unsupported foreground measurements. NOT a proven cause or a certified surface reconstruction. Retains all original observations in Step6 and stores the training-pair label arrays separately.

For each source measurement, project to each of the other five training cameras, inspect a full 3x3 valid depth neighborhood. If depth range <= smooth threshold: closer than neighborhood by > tolerance = foreground conflict candidate; farther = behind candidate; center depth and 3D separation within tolerance = compatible candidate. Otherwise unresolved. Labels are experimental; multiple views can be wrong together, and absence of conflict is not confirmation. No reciprocal identity or rigorous sensor uncertainty asserted.

Compare baseline, no_conflict, supported_no_conflict using identical Step11 proxy intersection code, target rays, radius and cap. A mask affects only this observation; never deletes source geometry. All predictions are saved before target XYZ/RGB/crop read. Use both own admitted coverage/error and common admitted subset; state_counts in metrics describe full query set. Frame180 has been used for development and cannot be called a blind test. Target camera calibration is supplied. No raster splatting or Z-buffer. Does not integrate KAN or fit support planes yet. Use unchanged Step11 reference and source files.

Scripts not yet executed by assistant (local runtime unavailable). Run selftest on workstation first. Requires NumPy and SciPy.

From repo root, existing Python311 verified by owner:

    & "$env:LOCALAPPDATA\Programs\Python\Python311\python.exe" research/STEP12/selftest.py
    & "$env:LOCALAPPDATA\Programs\Python\Python311\python.exe" research/STEP12/consistency_ablation.py --step6 "$env:USERPROFILE\Downloads\argon_step6_correspondences.npz" --r3d "$env:USERPROFILE\Downloads\2026-11-30--20-02-18.r3d" --out "$env:USERPROFILE\Downloads\argon_step12_consistency" --target 180 --stride 4

Use a fresh output directory. Preserve generated NPZ evidence privately. Return report.json. No parameter selection on target scores for a claimed blind evaluation; future validate on separately captured views.
