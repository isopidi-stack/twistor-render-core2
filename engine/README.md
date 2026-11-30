# ARGON | Truth before pixels

**Ad veritatem.** A Penrose-inspired mathematical reference engine for recoverable geometry, spacetime observations and continuous optical histories. Consolidation checkpoint, 2026-11-30.

A picture is an observation, not the authoritative scene. Argon keeps the mathematical state, the observer, the transformations and the evidence needed to reproduce an observation. A numerical backend or a learned predictor may fail to resolve information; that is not permission to destroy it.

## Start here

- [argon.js](argon.js): one dependency-free CommonJS mathematical module; create an instance with engine().
- [MATH.md](MATH.md): the governing equations, assumptions, proofs and distinctions.
- [API.md](API.md): actual supported contracts and examples.
- [FINDINGS.md](FINDINGS.md): historical experimental findings, real capture evidence and negative results.
- [START_HERE.md](START_HERE.md): compact research recovery anchor for a new collaborator or chat.
- [MODULE_MAP.md](MODULE_MAP.md): exact distinction between integrated mathematics and archived experiments.
- [SELFTEST_RESULTS.json](SELFTEST_RESULTS.json): 2,747 fresh internal assertions in 38 counted categories; 85 top-level API entries (including constants and the optical namespace).
- [selftest.js](selftest.js): executable regression suite.
- [demo.js](demo.js): tiny actual optical observation renderer, producing PPM and retained numerical evidence if admitted.

Requires a modern Node.js runtime (Node 22 recommended). No external packages. From this directory:

    node selftest.js
    node demo.js

The demo creates a new argon_demo directory in the current working directory, refuses overwrite, and writes the full exact represented state and interval histories. A PPM is written only when every RGB display code is admitted. The actual 5x5 synthetic control in the selftest admitted all 25 pixels. This is not the full-resolution cyan-and-amber scene or a rendered real shoe.

## Architecture

    acquisition or authored scene (immutable authority)
      -> event planes Gr(2,4) / null rays CP^3
      -> exact observer and relational frame transport
      -> recoverable chart / lift / depth / local fiber representations
      -> spatial-temporal links, exact residuals, observer requirements
      -> ordered continuous optical operators with numerical enclosures
      -> observer-specific admitted RGB, or explicit unresolved result

Two distinct workflows:
1. Measured capture: exact decimal/dyadic XYZ, RGB, detector ordering, camera generators and timestamps. encodeCapture/decodeCapture factor ray depth and retain every XYZ residual. encodeAtlas/decodeAtlas preserve local chart coordinates and optional observation-group residuals. These APIs accept structured in-memory values; the previous workstation importers and full capture datasets are NOT bundled. Only the documented fields are encoded; preserve source files and all unsupported attributes externally.
2. Authored scene: exact rational event and spinor produce a unit direction; static continuous anisotropic Gaussian sources supply absorption and source functions. observe and renderFrame evaluate finite-path optical histories with outward fixed-point enclosures. No required triangular scene primitives, raster Z-buffer or scene voxelization. A detector grid is an output sampling domain, not scene geometry.

The exact ray geometry passes directly into interval arithmetic, with no intermediate binary64 rounding of the spinor-derived direction. Physical Gaussian material metrics remain specified in the selected real spacetime chart. This is not a fully intrinsic conformal radiative-transfer theory. Neither an isolated twistor nor an RGB pixel uniquely determines a scene; unobserved geometry is unresolved, not hallucinated.

## What is different about the design?

- Invertible projective and relational geometry is independent of displayed RGB.
- Every local representation has an explicit recovery map. A predictor has a residual, not a license to invent.
- Backward observer adjoints and inverse coordinate transformations are different operations.
- An optical observation has an enclosure and a requested accuracy. Display quantization is admitted only if both interval endpoints give the same code.
- Real capture results establish model-specific redundancy: the reported 16-frame decimal XYZ representation reduced from 9,134,165 to 4,971,001 bytes with all coordinate corrections retained. This is a payload comparison from the workstation experiment, not a benchmark of this new JSON reference codec or a universal codec claim.
- Shared multi-view geometry can cost MORE to store: Step 7 reported 17,292,086 versus 15,049,053 bytes for all-scene geometry. Preserve this result, including the open grouping-audit findings.

## Intellectual foundations and credit

Roger Penrose's pioneering twistor theory is the mathematical inspiration and foundation of the incidence layer. We gratefully credit his original construction of projective twistor space and its spacetime correspondence:

- Roger Penrose, *Twistor Algebra*, Journal of Mathematical Physics 8 (1967), 345–366. DOI: https://doi.org/10.1063/1.1705200
- Michael Atiyah, Maciej Dunajski and Lionel J. Mason, *Twistor theory at fifty: from contour integrals to twistor strings*, Proc. R. Soc. A 473 (2017), 20170530. DOI: https://doi.org/10.1098/rspa.2017.0530

Argon's particular combination of rational reference algebra, observation histories, residual codecs and capture experiments is independent engineering research. It is not authored, endorsed or certified by Penrose. The cohomological Penrose transform and Penrose–Ward correspondence are inspirations, not implemented equivalences. Do not present classical observer correlations as quantum entanglement, or claim a photon contains arbitrary scene information.

## Release posture

A runnable research reference, not a production renderer or independently audited numerical library. A future commercial implementation can preserve this reference API and add optimized backends subject to differential testing and explicit precision admission. No speed targets, performance superiority claim, physical sensor accuracy certification, general relativity solution, GPU implementation, KAN training or novel-view reconstruction of the captured object is claimed. The wire JSON format is for trusted reference objects only, not a hardened untrusted-input interchange format; reserved integer tag, memory bounds, schema validation, deterministic cross-language format and security audit are future work. No license is newly asserted by this checkpoint; clarify licensing before distribution as a commercial product.

The original upstream and formal Gate 9J.1 project remain separate and unchanged. Private capture source data and images are deliberately not published. All earlier tracked research files remain intact; some historical binary archives were never uploaded. See ../docs/PUBLICATION_STATUS.md.

## Windows reproduction update (2026-12-01)
Owner reports successful Node.js v26.13.1 execution of the full 2,747-assertion reference suite and 5x5 demo (25 admitted, zero unresolved, PPM written). See [WINDOWS_VALIDATION.md](WINDOWS_VALIDATION.md) for scope and [WINDOWS_REPORTED.json](WINDOWS_REPORTED.json) for reconciled results. The previous workstation execution blocker is closed for this reported finite suite only; independent audit, full shoe atlas and commercial qualification remain open. Original code and historical result text unchanged.
