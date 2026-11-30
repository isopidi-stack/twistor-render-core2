# M20 continuity addendum

Read CONTINUITY.md, INVARIANTS.md and CONTINUITY_M17_M19.md first. M20 is exploratory research only.

M20 demonstrates three separate numerical failure modes: rounded dense Hermitian forms can erase a positive norm; rounded transformed coordinates can destroy information before a factorized inverse; even an exactly computed rational observation may not admit a binary64 value within the requested tolerance.

Permanent proposed numerical contract:
1. Authoritative represented inputs and exact generator/factor provenance survive every derived coordinate or observation operation. Derived matrices, lifts and rendered outputs are not replacements for the original geometry.
2. For nonzero independent source frame S_i and Y with h_i!=0, construct exact homogeneous relational coordinates using Ctilde_i=S_i^T J prod_{j!=i}h_j. Recover with adjugate and retain common scaling. Transport the Hermitian structure, not just coordinates.
3. A conditioning heuristic ranks candidates but cannot authorize an approximation. For rational observation N/D, D>0, exact acceptance tests |xD-N|<=epsilon D. If no binary64 output can meet the tolerance, retain the exact ratio, escalate precision or report unresolved.
4. Preserve the original structured transformation chain and distinguish exact reversibility from numerical evaluation. Four alternating SU(2,2) shears reverse exactly using dyadic arithmetic through exponent 1000, while sequential binary64 fails already at exponent 26.
5. Higher-degree Veronese lifts remain constrained views. Recovery through four pivot monomials does not imply every other lifted observable is faithfully represented; at degree 10 and relative exponent 600, 282 of 286 nonzero monomials underflow. Preserve base and symbolic monomial structure.
6. Separate represented input fidelity from exact physical geometry, complex projective phase from physical wave phase, rational gates from transcendental error enclosures, and experimental results from certification.

Source and measured results: ../research/M20/README.md. All experiments use represented M19 geometry or explicitly synthetic stress inputs. No new image or full per-pixel history was created in M20. Original Argon and formal Gate 9J.1 unchanged.

Next: M21 precision-admission algebra and bounded physical optical evaluation. Derive outward enclosures for Gaussian depth and emission and carry them through optical-history composition. Preserve negative results; no speed targets.
