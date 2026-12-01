# Step15 — exact rational residual-band preimage

Uses unmodified engine/argon.js and STEP14/surface.js. The trusted reference API createBand(a,S).solve(input,lower,upper) accepts the same exact rational ray/chart/model input as Step14. Returns clipped domain and a sorted union of disjoint closed parameter intervals where lower <= ray height - learned graph height <= upper. No world conversion, global occlusion or optical material integration in this step. Finite input model limits inherited from Step14; not hardened for arbitrary hostile inputs.

Proof: on each Step14 refined segment residual g(s) is affine and continuous. If constant, keep whole segment iff it lies in closed band. Otherwise solve inequalities via exact rational division, intersect with segment. Union all and merge touching intervals. Includes zero-width band, point domain, disconnected components, boundary coincidences, clipping. Alternate algorithmic cross-check boundaryReference uses two shifted graphs and midpoint tests, sharing Step14 solver. All 4617 synthetic checks executed in JS. See SELFTEST_RESULTS.json and CAPTURE_RESULTS.json (actual private input replay executed in JS). Native Node workstation replay pending for Step15. Independent direct height evaluator in independent_height.js has separate BigInt arithmetic and no core imports. It checks original recorded residuals and outputs aggregate unrounded height statistics.

A residual band is a declared mathematical set, NOT a physical enclosure without independently justified assumptions. Capture diagnostic uses per-patch observed min/max residuals from historical all-view fit; membership is guaranteed by construction for observed vertical locations, so controls test exact solver behavior only. Wide local oblique/parallel controls are not novel-view validation. Rectangular UV support may contain holes or unseen points. No inference from no repeated integer UV pairs to physical single-valuedness. Do not erase original heights or measurements.

From repo root, use existing private export (never commit it):
    node research/STEP15/selftest.js
    node research/STEP15/independent_height.js PRIVATE.json NEW_HEIGHT_REPORT.json
    node research/STEP15/capture_band.js PRIVATE.json NEW_BAND_REPORT.json

Output paths must not exist. Input digest pinned to Step14 owner export. Send only aggregate reports. Next: fit models exclusively from training views, establish actual support and error assumptions and compare on held-out views, retaining unresolved/multiple hypotheses. No Z-buffer, raster splats, deletion or modification of old engine.
