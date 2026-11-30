# Twistor Render Core 2 — Argon successor

**Ad veritatem.** Exploratory research through M16-B (2026-11-30).

The native mathematical core is projective twistor geometry, not triangle tessellation or a raster Z-buffer. Preserve geometric information and mathematical correctness before performance. The application layer may build on this core; it must not dictate its mathematics.

- [Research continuity and next experiment](docs/CONTINUITY.md)
- [Mathematical invariants](docs/INVARIANTS.md)
- [Archive custody index](docs/ARCHIVE_SHA256.txt)
- [M16-A: native atlas](research/M16A/README.md)
- [M16-B: Cartan algebra, conformal observation and relativistic transfer](research/M16B/README.md)
- [M16-B experiment](research/M16B/experiment.py) and [precision stress](research/M16B/precision.py)
- [Milestones M1–M16B](research/)

Original upstream: [twistor-render-core at f0f11ad](https://github.com/isopidi-stack/twistor-render-core/tree/f0f11adb8b08306b60fc103e3cf09de4b251d5be). Founding contract: [15133ca](https://github.com/isopidi-stack/twistor-render-core2/blob/15133ca48a8b44e3ce8159e8d0a7e3586e63a38b/README.md).

## Research status

The branch includes a verified text-source checkpoint, not the complete binary archive collection. The custody index identifies the original local packages; a hash is not evidence that the binary itself is on GitHub. Full recovery packages include source, numerical data, images, counterexamples and historical PAOHA archives. Some earlier experiment dependencies and outputs are in those packages rather than this initial checkpoint. No formal certification, production renderer release, or general performance advantage is claimed. Original Argon and Gate 9J.1 are separate and unchanged.

## Running the latest experiment

From research/M16B, install requirements.txt into an isolated Python environment and run experiment.py then precision.py. These are research experiments, not a production API. Windows and the proposed 1024×1024×120 workload have not been qualified. Results depend on numerical backend and represented inputs. Preserve the archived original output separately before rerunning.
