# Twistor Render Core 2 — Argon successor

Exploratory research, founded 2026-11-30. Native CP^3 geometry, not a triangle renderer. Original foundation: [twistor-render-core](https://github.com/isopidi-stack/twistor-render-core/tree/f0f11adb8b08306b60fc103e3cf09de4b251d5be). PAOHA v0.1–v0.11 supplies the persistent optical-history and dual-observation research lineage; those archives are not yet imported here.

## Governing principles
- Standard four-component projective twistors, Hermitian incidence, null-ray admissibility and spin-frame cameras.
- No triangle tessellation or raster depth buffer in the native scene/rendering representation. Visibility and optical transfer still require correct physical laws.
- Preserve geometric information; resolve observables; use forward and adjoint transport; exploit covariance rather than force approximation.
- Investigate reversible representation changes and explicitly defined higher-dimensional lifts to simplify evaluation. No UNIQUANT dependency or assumed physical gauge equivalence.
- Keep historical five-component GPO extensions distinct from standard CP^3; matrix entries are not independent state dimensions.
- Preserve negative results and compare against independent Cartesian references. No production certification is inherited; original Gate 9J.1 and frozen baselines remain untouched.

## Projective covariance and representation lifts
For the twistor Hermitian form J of signature (2,2), SU(2,2) preserves J and acts projectively on CP^3; it does not increase dimension. SU(4) instead preserves a positive definite Hermitian form and is not generally the physical conformal group. A higher-dimensional representation requires an explicit embedding E and a recovery map on its image, plus a specified metric, admissibility constraints and observer transformation. For example the quadratic Veronese map [Z] -> [Z tensor Z] into CP^9 is injective, with image constraints; it is equivariant under the symmetric-square representation of linear transformations. It adds coordinates, not intrinsic information. This is a candidate research construction, not an implemented renderer.

For a measure mu and observer g, a bijection T onto its image yields integral g dmu = integral (g composed with T inverse) d(T_*mu). This is representation covariance, not a guarantee that a physically transformed scene with a fixed camera looks the same.

## First test program
1. Verify SU(2,2) metric preservation, homogeneous scaling and incidence under admissible transformations; test chart/infinity exclusions.
2. Verify reversible higher-dimensional lifts and reject off-image states; compare induced group actions and observer pullbacks.
3. Evaluate the same native incidence scene directly and through the lifted representation, with an independent Cartesian reference. Record error, work, memory and overhead.
4. Reconnect corrected Robinson conformal footprint transport q=(w0+s)/w0, harmonic multipliers and dual pairing to the optical history algebra; distinguish infinitesimal from finite footprints.
5. Investigate restricted Robinson–Villarceau correspondence as an alternative representation; do not assume arbitrary curves or topology are equivalent.
6. Reproduce original filament scenes with the corrected congruence; retain counterexamples, visibility failures and numerical conditioning.

Status: founding research contract only. No executable implementation, test results or archive transfer in this commit.
