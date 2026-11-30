# Windows reference-engine reproduction — 2026-12-01

Owner supplied terminal output for node --version (v26.13.1), node selftest.js and node demo.js, with successful exit-code guards. Previously verified detached checkout 7819db5bea5e57de521db32237de179d4f6f791d; current log does not independently rehash the local commit or generated artifacts. The core and tests in the parent remote documentation checkpoint are unchanged.

All 2,747 counted assertions in 38 categories passed. All 25 synthetic linear RGB codes admitted, zero unresolved, demo reports ppmWritten:true. The transcribed counts, pixels and coarse/refined enclosure widths exactly match SELFTEST_RESULTS.json fetched at parent b543ab3e41d1df2e6706199e38e08e593b81642b. The numerical midpoint diagnostic is compared separately: exact numeric equality=false; maximum absolute difference=2.220446049250313e-16. The midpoint is a binary64 diagnostic, not a rigorous independent oracle. Do not claim byte-identical cross-platform evidence or independently verified generated image files.

Scope: first owner-reported Windows execution of the consolidated finite reference suite and small synthetic demo. Not an independent audit, full real-capture replay, arbitrary scene validation, performance qualification or commercial release. The historical qualification text printed by selftest is kept unchanged as part of the original executable evidence. Step 7 and Step 8 audit items remain open; see STEP8_WORKSTATION.md. No executable, source mathematics, or private data changes in this checkpoint.

See [WINDOWS_REPORTED.json](WINDOWS_REPORTED.json) for the transcribed report and comparison. Local demo files should remain untracked and be preserved separately if needed. Do not rerun demo into an existing output directory.
