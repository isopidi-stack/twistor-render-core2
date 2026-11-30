# M20 — Precision-preserving geometric transformations

Ad veritatem. Exploratory numerical and exact-algebraic laboratory following M19, not a production or certification milestone. No speed target. Original Argon and Gate 9J.1 remain separate.

## Authority and arithmetic

M19/results.json at commit 9d2ca442ee338dc5835d927db010a268e575ebda supplies 48 filament-axis twistors, three selected camera rays, and three reference-twistor frames. All experiments use those represented input components, not hypothetical exact physical inputs. JavaScript binary64 and arbitrary-size BigInt were used in the available execution environment. No new render, full image replay, workstation run or Node-specific execution was performed. Node entrypoints are supplied for reproduction.

Finite binary64 values have exact dyadic representations n*2^e. Exact complex products, sums and Hermitian contractions permit comparison with the rational direction computed from the original represented spinor. Integer quotient rounding supplies the closest binary64 result for these finite direction components. The tests include tie, subnormal and ratio sanity checks, but are not a general audited arbitrary-precision library.

## Structured contraction

For r=C conj(Z), B=C^-1 and Hermitian Q, r^H B^H Q^T B r = Z^H Q Z. Factorized evaluation forms Br before contracting Q^T. Positive-semidefinite Q^T=P^H P gives ||PBr||^2; this does not repair earlier rounded coordinates. On 51 states and three M19 frames, maximum direction errors (dense, factorized):
- A: 8.604228440844963e-15, 6.938893903907228e-16
- B: 3.83026943495679e-14, 1.1102230246251565e-15
- C: 3.064215547965432e-14, 2.3869795029440866e-15

Exact accumulation using the rounded dense matrix can still fail to improve the result (B: 4.596323321948148e-14). Direct binary64 spinor evaluation max 1.1102230246251565e-16 against the rounded exact reference.

Synthetic invertible coordinate shear: original norm 15/32. At scale 2^26 dense evaluation gives zero norm. At 2^50 factorized direction error ~0.25225, even exact evaluation of the rounded transformed coordinates has the same error. Retained exact transformed coordinates and exact inverse recover the original through 2^1000. This first stress test is a coordinate shear of a synthetic general CP3 state, not a physical Lorentz transform.

## Reconstruct exact reference frames

From each stored source S_i and Y, set h_i=h(Y,S_i), and Ctilde_i=S_i^T J prod_{j!=i} h_j. Ctilde=(prod h_i)C, so no division is needed. Retain the original represented source components and exact factors; adj(Ctilde) replaces an explicit rounded inverse. The common scalar is accounted for in Hermitian form evaluation. Results: 3 rank/adjugate tests, 153 exact state recoveries, 765 Hermitian identities, 459 frame transitions, 153 independent source-gauge checks. The largest normalized integer mantissa in the tested homogeneous relational coordinates had 493 bits. These sizes are measured, not limits.

A separate exact null twistor is propagated through four noncommuting alternating upper/lower SU(2,2) shears, each anti-Hermitian off-diagonal block scaled by powers of two. Each step preserves nullness exactly and inverse chain recovers the original for exponents 10,26,53,100,500,1000. Ordinary binary64 sequential application and reversal gives projective residual ~0.899 at exponent 26, and nonfinite output at 500 and 1000. Exact intermediate mantissa up to 4008 bits at exponent 1000. No physical radiance covariance is claimed. A stored factor chain is recoverable provenance, not a guarantee of accurate binary64 application.

## Precision-aware observation gate

Use the dimensionless sum of absolute evaluated real terms divided by absolute spinor-norm contraction as a candidate ranking heuristic, not a certified error bound. The selected factorized maximum measured error over 51 states was 6.661338147750939e-16, compared with worst fixed-frame factorized 2.3869795029440866e-15. Exact acceptance evaluates |x D-N| <= epsilon D for D>0 using dyadic arithmetic, where N/D is the represented original spinor direction component, x a binary64 candidate and epsilon a represented absolute tolerance. All three components must pass. No rounded subtraction of two approximate results is used. At epsilon=1e-15 selected factorized passes 51/51; 2e-16 passes 20/51; 1e-16 passes 4/51. Correctly rounded nearest binary64 passes all 51 at 1e-16, but only 9/51 at 1e-17; the remaining 42 cannot meet the tolerance with any binary64 vector. Exact ratios, higher precision or explicit unresolved status are required. No claim this gate covers Gaussian integrals, arbitrary transformations or physical input uncertainty.

## Higher degree lifts

For degree d, use every monomial r^alpha with |alpha|=d, dimension binom(d+3,3)-1. Pivot r_k!=0 recovers [r] from monomials r_k^(d-1) r_j, no d-th roots. Equivariance under Sym^d(T) verified for specific complex linear shears, their composition and inverse. All 24 Gaussian-integer test states were exercised at degrees 2,3,4,6,8,10. Total 181,920 counted assertions (pivot, selected quadratic binomial constraints, two shear covariances, inverse chain, gauge). The constraints tested are not an exhaustive ideal-membership verifier. No new physical degrees of freedom.

Binary64 relative-scale experiment r=(1,2^-e,2^-(e+1),2^-(e+2)). At e=600, degree 10 has 282/286 nonzero mathematical monomials rounded to zero; four pivot monomials still exactly recover the represented original coordinates. Thus projective recoverability alone does not establish that every lifted observable is preserved. Common homogeneous rescaling to a max-magnitude chart removes avoidable common-scale overflow/underflow in the separate tested family but not extreme relative scales. Retain the base and monomial exponents or exact scaled values, with precision provenance.

## Reproduction

From research/M20:
- node precision.js
- node exact_frames.js
- node acceptance.js
- node higher_lifts.js

Original results are separate JSON files; redirect reruns to new files. No dependencies beyond Node standard library. The code ran in the available JavaScript environment, not independently on Windows or Node. The local Python/container runtime was unavailable. This increment does not generate images or full optical histories.

## Next

Develop a precision-admission interface with immutable authoritative geometric expressions, derived chart/lift views, error witnesses and unresolved outcomes. Extend exact/interval admission from rational spinor observables to Gaussian exponentials and erfc with outward enclosures, then propagate those bounds through ordered optical histories. Do not replace a physical history with an observer-specific approximation or silently discard underflowed components. No speed objectives, no certification claims.
