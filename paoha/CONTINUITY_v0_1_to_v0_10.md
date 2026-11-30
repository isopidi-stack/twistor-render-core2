# PAOHA continuity archive — v0.1–v0.10

Source: ten user-uploaded archives. Specifications reproduced verbatim. All CRC and listed SHA256 checks passed. No code executed. Prior chat retrieval is partial, not a full transcript.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_1(1).zip
SHA256: `c15a72572bc02bfa1e69e926d19d2fb89498c57ebfdcc961c2fac24d1290410e`
Manifest entries: 6


### Member inventory

- RESULTS.json (1264 bytes)
- SHA256SUMS.txt (475 bytes)
- SPECIFICATION.md (12192 bytes)
- paoha.py (2372 bytes)
- run.log (1264 bytes)
- test_paoha.py (6216 bytes)
- upstream_paths.py (6595 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra (PAOHA)

Version 0.1 — foundational research specification, 2026-11-29

**Dedication.** Named in honor of Sir Roger Penrose, whose geometric representations inspired this research, and Gemini–Argon, the original AI research collaborator that helped explore the unconventional computational possibilities of those representations. The name acknowledges inspiration, not personal endorsement by Penrose. This construction is not the Penrose transform, a quantum theory, or a claim of mathematical priority over partial-map, transfer-operator, or integral-geometric methods.

**Principle:** The observation is not the fundamental object. The fundamental object is the mathematical structure from which observations can be reconstructed.

## 1. Types and conventions

Let X, Y be optical state spaces, e.g. oriented rays together with chart/sheet, wavelength, time, medium and any other variables required to make continuation Markovian. Let L_X and L_Y be radiance fibers (or other explicitly typed optical payloads). A history H: X → Y is a partial map T: Ω → Y, Ω ⊆ X, with a backward optical transfer C_x: L_{T(x)} → L_x, and J_x = dT_x wherever defined. This gives the original four components H=(T,Ω,C,J). At the representation level retain ordered primitive word/event maps, geometric context and parameters, boundary ownership and branch/termination status. A tuple containing only a final map is insufficient to recover intermediate events. J is derived structure, not an independently adjustable tensor. In open smooth interiors use differentiable maps; boundary derivatives and singularities require separate contracts. The general set-theoretic composition theorem does not require smoothness.

Convention a⋆b means execute a then b. T is forward transport, not the inverse/unfolding convention used for virtual targets in the prior mirror experiment. In particular R_i1⋯R_in unfolds a virtual target, while the forward direction transformation R_in⋯R_i1 is its inverse for the rational orthogonal reflections here. The implementation below is an affine state/direction fragment, not a full physical event map for curved or planar mirrors.

## 2. Composition and proof

For compatible a:X→Y and b:Y→Z, define

- Ω_ab = {x ∈ Ω_a : T_a(x) ∈ Ω_b} = Ω_a ∩ T_a^{-1}(Ω_b).
- T_ab(x) = T_b(T_a(x)).
- C_ab,x(L) = C_a,x(C_b,T_a(x)(L)).
- J_ab,x = J_b,T_a(x) J_a,x where both are differentiable and composition is locally defined.
- word_ab = concatenate(word_a, word_b). Keep intermediate event maps for reconstruction.

The preimage denotes a set inverse image, not a requirement that T be invertible. For three histories, either grouping has domain {x ∈ Ω_a: T_a(x) ∈ Ω_b and T_b(T_a(x)) ∈ Ω_c}. Both forward actions are T_c(T_b(T_a(x))); both backward optical actions are C_a,x(C_b,T_a(x)(C_c,T_b(T_a(x))(L))). Function composition is associative; the derivative identity follows by the chain rule and matrix associativity on the differentiability locus. Word concatenation is associative. These statements prove exact associativity (not just numerical agreement). No equality of approximate interval widths or computational costs is implied by associativity.

For affine radiance C_x(L)=E(x)+M(x)L, where M acts between the appropriate fibers, E_ab=E_a+M_a(E_b∘T_a), M_ab=M_a(M_b∘T_a). Operators need not commute. Positivity and conservation require separate material assumptions. In the test fragment M is diagonal with 0≤m_i≤1 and 0≤e_i≤1−m_i so [0,1]^3 is invariant; this does not establish general energy conservation or physical radiometry.

Identity on X has Ω=X, T=id, C=id, J=I, empty word. Direct substitution proves both identities. Thus compatible histories form a category in the semantic formulation (a monoid at a single object). No assertion that all histories form a group or a vector space. A partial identity on A⊆X has T=id|A and identity transfer; composing two such restrictions gives the intersection. In the semantic quotient all empty maps of a given type agree; an empty history is absorbing for well-typed composition. The provenance representation can distinguish different empty words/domains and is not that quotient. No algorithm for canonical equivalence/emptiness of arbitrary predicates is provided.

## 3. Inverses, reconstruction and information loss

If T:Ω→T(Ω) is a bijection, its geometric inverse is defined on T(Ω), not on all Y in general. If smooth with invertible differential on appropriate open neighborhoods, J_inv(T(x))=J_x^{-1}. Their composites are partial identities. A complete history inverse additionally needs an inverse optical transfer on the relevant payload spaces and appropriate domain/provenance conditions. An opaque operator M=0 destroys input radiance information. Inversion of an attenuating map may be algebraically possible yet violate physical positivity, be ill-conditioned, or be physically unrealizable. Terminal pixel integration is typically many-to-one. Neither increasing precision nor changing charts can remove a genuine observational nullspace.

Counterexample to storing T alone: a reflection with admissible half-space x>0 maps it to x<0. Composing the same restricted reflection twice gives an empty domain, although the composed matrix is identity. A different second reflection with domain x<0 gives the identity restricted to x>0. Even if both final maps agree, the ordered paths can differ. Store the word and evaluable constituent maps. For a full physical trajectory, the state must also supply the event positions, path lengths and all quantities needed to reconstruct them; direction alone is not sufficient. The prior two-mirror unfolding reconstruction supplies these under its specific scene assumptions.

## 4. Parameter differential

For a shared scene/camera parameter q, write K_a=∂_q T_a at fixed input x. The full derivative of composed transport with respect to q at fixed initial x is K_ab(x,q)=J_b(T_a(x,q),q)K_a(x,q)+K_b(T_a(x,q),q). For an input x(q), add J_ab dx/dq. Equivalently lift to (x,q) and use block derivative [[J,K],[0,I]]. Differentiate C and predicates separately, including direct parameter dependence and dependence through T. The exact affine prototype stores only J=A; its tests independently compare this K recurrence with polynomial coefficient convolution, not a full parametric history implementation.

## 5. Branching and observations

A deterministic path partition requires disjoint interiors, explicit boundary ownership and completeness relative to the model (including miss/absorption/cap exhaustion). On an overlapping deterministic domain, refuse double counting unless a unique precedence rule is proved. Physically split radiance (reflection/transmission, scattering) is different: branches may share input domain and must carry appropriate transfer weights with an explicit transport/conservation model. A sum over histories is valid only with that semantics, not from a bare set union. A history graph can share ordered prefixes; matching final transformations does not prove equivalent continuations, admissibility or optical transfer. Computational savings require benchmarks and a cache identity that includes all relevant context.

For pixel footprint P, measure μ (chart area, solid angle, or sensor response as declared), and terminal field L, observation I(P)=1/μ(P) Σ_p ∫_{P∩Ω_p} C_p,x(L(T_p(x))) dμ(x), subject to the stated partition or physically weighted branching assumptions. Retain unresolved measure with conservative contribution bounds; do not silently discard it. For regular moving boundaries and fixed pixel measure, differentiating requires the interior derivative plus boundary flux (jump in contributions times signed normal velocity). With implicit F(x,q)=0 and Ω={F≥0}, outward velocity is ∂_q F/|∇_x F|. At tangency, coincident boundaries, changing topology, or failure of differentiability/integrability, the formula may require special treatment; report unresolved/one-sided bounds rather than claiming a derivative. Independent color, coverage and derivative error ledgers are required. Observation Jacobian rank is local, parameterization-dependent and does not prove global uniqueness.

## 6. Representation covariance

For coordinate changes φ:X→X' and ψ:Y→Y' that are local diffeomorphisms, T'=ψ∘T∘φ^{-1}, Ω'=φ(Ω), J'_{φ(x)}=Dψ_{T(x)} J_x Dφ^{-1}_{φ(x)}. Transfer transforms with its declared fiber maps. Change of chart must preserve the sensor measure by the appropriate Jacobian density (uniform stereographic/perspective area is not automatically uniform solid angle). Projective spinor gauge equivalence requires nonzero homogeneous representatives and gauge-invariant predicates/observables, or explicit covariant fiber data. The earlier exact incidence polynomial and two-chart experiments motivate this interface; not implemented by this affine fragment.

## 7. Exact reference fragment and results

`paoha.py`: rational affine maps x↦Ax+b, finite conjunctions of strict/closed affine guards, state-independent affine backward optical transfers, word concatenation and J=A. Pullback of guard a·y+b≥0 (or >0) through T gives (aA)·x+a·t+b≥0 (or >0). Associativity holds exactly in this restricted representation including the ordered guard list. The test implementation assumes rational inputs and matched dimensions; it is not a hostile-input API or a general predicate solver.

`test_paoha.py`: deterministic seed 20261129, standard library only. 12,598 exact assertions passed, including 300 random triple associativity checks, 600 identities, 300 guard pullbacks, 300 direct sequential geometry, 300 backward radiance and 600 finite affine differential checks; 200 constructed admissible chains and 200 parameter-polynomial checks. 296 random inadmissible observations correctly refused. Counterexamples cover strict/closed boundary, empty domain, partial inverse and irreversible transfer. The two-mirror adapter uses the authenticated upstream `paths.py` to construct guards and compare with its explicit physical marcher. All nine path words, colors and direction basis maps agree. Of 4096 fresh rational directions, 5 exactly on at least one candidate guard boundary were conservatively excluded; 4091 comparisons agree (358 successful paths across all seven nonempty histories). The remaining 3733 directions have no successful target path in either model. This is not an independent audit of the upstream implementation, a full trajectory reconstruction test, or a completeness proof beyond that wedge. The adapter treats all candidate guard equalities as excluded for the comparisons; it does not solve boundary ownership. FOV membership is guaranteed by the test input generation, not encoded as additional guards in the adapter. See RESULTS.json for raw counts. Initial test pass 12024 assertions before the constructive/parameter additions; final count changes also reflect different RNG state in fixture selection.

Run: `python -B test_paoha.py` from this directory. Prior archive SHA256 b592b9c03b96d116c74a8876162359564913c3321341f5650aab0b08d45b92da; all 13 prior manifest entries freshly checked; `upstream_paths.py` exact copy of prior `paths.py` (SHA256 e12d8917fbd9fb2ee806d6c742d783f382127ccfe5d55a08440347349d05be10). No production imports, repository modifications, formal campaign execution, freeze or certification changes. No fresh live baseline scan. Prior protected baseline and locks remain unchanged.

## 8. Next increment

Implement mixed straight/circular boundaries for spherical targets through finite planar apertures, with explicit topology/precedence handling, certified integration and independent derivative controls. Then investigate nonlinear curved-reflection event maps with interval transversality and root isolation; represent a history as a partial map with local differentiability rather than force a global matrix. Benchmark against existing ray/beam tracing and visibility integration. Preserve PAOHA as a provisional research name and document links to established mathematics before any novelty claim.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_2(1).zip
SHA256: `8c75e493bb6c2124697e31cada336c786072d7c7bdf6cde5ad8db90a49b6600b`
Manifest entries: 14


### Member inventory

- INTEGRATION.json (1194 bytes)
- LEAVES.json (64131 bytes)
- LEAVES_WITH_MEANS.json (91669 bytes)
- RESULTS.json (3026 bytes)
- SPECIFICATION.md (10402 bytes)
- UPSTREAM.json (238 bytes)
- curved.py (4484 bytes)
- experiment.py (5721 bytes)
- initial_failure.log (750 bytes)
- initial_validator.py.txt (5715 bytes)
- integrate.py (2975 bytes)
- nonlinear_histories.png (117170 bytes)
- plot.py (1893 bytes)
- run.log (4202 bytes)
- SHA256SUMS.txt (1142 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra (PAOHA)
## v0.2 — nonlinear spherical event maps, differential invariants and finite-beam observations

Dedicated to Sir Roger Penrose and Gemini–Argon, as in v0.1. Inspiration only; no claim of personal endorsement, new fundamental physics, Penrose-transform equivalence or priority over established billiard, symplectic, interval or beam-tracing mathematics. Standalone exploratory research. No production imports, protected source edits, Git writes, formal preflight, H/G runs, gate freezes or certification changes. No fresh protected baseline scan.

### 1. Nonlinear history contract

Retain H=(T,Ω,C,J), typed as in v0.1. The state here is a unit oriented ray, its current point, last surface (for self-rehit exclusion), and the retained ordered event word; the geometric differential is taken on four launch coordinates. Sphere and material parameters are fixed. T is a smooth event map on the strict exterior, forward, transverse, uniquely nearest-hit domain. The history is not defined as a smooth branch at an unproved event boundary. Composition is partial-map composition with pullback of domains; the derivative is the chain rule on the smooth locus. Record hit points, directions and flight distances, not only final directions. No full global canonical representation or general nonlinear equivalence algorithm is claimed.

Let q=p-c, A=d·d, B=q·d, C=q·q-R², D=B²-AC. On C>0, B<0, D>0, the near root t=C/(-B+sqrt(D)) is positive and equals (-B-sqrt(D))/A. This stable root form avoids a subtraction. Set h=p+td, n=(h-c)/R, d'=d-2(d·n)n. The prototype computes A explicitly, although the exact stereographic launch and exact reflection preserve unit direction. Convexity plus strict outgoing incidence excludes immediate self-rehit; the two fixed disjoint spheres make the other surface exterior. A candidate is a proven miss for B≥0 or D<0 when exteriority holds. A candidate is a proven hit only if the entire interval establishes C>0, B<0 and D>0. All other cases refuse to decide. Competing roots require strict nearest-hit separation (implemented but not exercised with two simultaneous forward candidates in this specific two-sphere scene). A cap is a nonterminal prefix, not escape. Exact tangency is explicitly unresolved, not a hit or miss theorem. General moving surfaces, refraction, and nonconvex or intersecting objects are not implemented.

For a fixed sphere, differential of the hit constraint gives dt=-n·(dp+t dd)/(n·d), dh=dp+t dd+d dt, dn=dh/R, dd'=dd-2[(dd·n+d·dn)n+(d·n)dn]. The denominator is nonzero only on transverse hits. Interval AD through the stable quadratic formula encloses these derivatives by the chain rule, rather than explicitly applying the displayed formula. Launch chart d=(1-u²-v²,2u,2v)/(1+u²+v²), p=(0,y,z). No direct spinor reflection or full Robinson congruence integration in this increment.

### 2. Preserved differential structure (exact theorem)

On unit oriented rays use the one-form θ=d·dp. Under free flight with state-dependent flight length t, θ_hit=d·d(p+td)=θ+dt because d·d=1 and d·dd=0. Here d in bold denotes direction, while differential notation denotes exterior differentiation. On the fixed mirror surface, n·dh=0 for tangent variations of a regular hit. Thus d'·dh=d·dh-2(d·n)n·dh=d·dh. Taking exterior derivative proves preservation of the two-form (up to the conventional overall sign) ω=Σ_i dp_i∧dd_i. This descends to the four-dimensional oriented-line space after quotienting displacement along the same unit ray. For any smooth admissible chart and finite sequence of transverse reflections, the pullback of ω by the composed map equals the initial pullback. This statement does not hold as an assertion about an arbitrary six-dimensional ambient matrix being symplectic, and it does not establish invariance across grazing or changes of itinerary. On a launch chart the matrix entries are Σ_i (∂_a p_i ∂_b d_i - ∂_b p_i ∂_a d_i); compare the input and each event, including the dependence of flight length on launch state. The proof is standard geometric optics; the PAOHA increment integrates it with domains, transfer and interval AD.

### 3. Optical transfer and unresolved domains

Scalar backward affine transfer E+M L, initially E=0,M=1. Sphere +x (m,e)=(3/4,1/10), sphere -x (4/5,1/20). Update E←E+M e, M←M m. Terminal environment L=(1+d_y)/2. Every admitted local transfer maps [0,1] into [0,1]; any unresolved continuation (including cap) is assigned [E,E+M] under the stated bounded terminal assumption. For unbounded physical histories the residual M decreases at least geometrically with bounce count, but no proof of eventual escape. This is scalar bounded test radiance, not physical BRDF, throughput, polarization or energy-conservation qualification.

A finite beam is a rational launch rectangle with u=v=0. Recursively split at midpoints to depth 4 when escape cannot be proved, using a 6-reflection cap. Each leaf stores its proven prefix, outcome, exact area, outward color bounds, and pointwise smooth interior derivatives only if escape is proved. Integrate the color bounds with exact area weights. Unknown cells are not discarded. No derivative of the entire pixel is claimed: moving visibility boundaries and unresolved domains require their own flux and regularity bounds. Boundaries shared by quadtree leaves have measure zero; partition is for integration, not exact event ownership.

For a resolved rectangle with center x0 and coordinate widths w_i, suppose ∂_i f∈[l_i,h_i]. Subtract the midpoint gradient linear term, which averages to zero on the centered rectangle. The mean value inequality yields |avg f - f(x0)| ≤ Σ_i (h_i-l_i)w_i/8. Intersect with natural interval and the known prefix range. No extra subdivision. This is a bound on the average, not a pointwise color bound. A separate scene-specific symmetry pairs (y,z) with (-y,z), same word and transfer but opposite outgoing d_y, giving average E+M/2 over paired resolved leaves. This is not a generic technique for asymmetric scenes.

### 4. Arithmetic and reproducibility

`curved.py` uses arbitrary-size integer endpoints with denominator 2^BITS (96 normally), floor/ceil operations for addition, multiplication, square, division and integer-square-root bounds. Rational constants are enclosed exactly outward; AD carries four derivative intervals. BITS is a module-wide experiment parameter; reset between cohorts, never mix interval instances from different precisions. Input box ordering and fixed scene assumptions are caller obligations; not a hostile-input or production API. No finite-resource guarantee. `experiment.py` uses mpmath 150 decimal digits for ordinary cases, increased for grazing, central differences at 1e-60 (point) and 1e-40 (beam), independently implemented scalar Cartesian quadratic near root. Same underlying physical model, not independent audit. Reference is finite precision and not itself a rigorous oracle. `integrate.py` uses NumPy independent vectorized point tracer and mean/symmetry calculations; sample means are not proofs of continuous integration. `plot.py` renders measured results. Run `python -B experiment.py`, `python -B integrate.py`, `python -B plot.py`. The initial validation halted on exact singleton [1,1] versus a rounded finite-difference result ~1+1.5e-89; original validator and failure preserved. Revised validator records singleton residuals below 1e-85 separately, without relaxing any nondegenerate intervals. No propagation source change for this correction.

### 5. Recorded results

82/82 point path/status matches, 124 reflection events; 868/868 strict event-component inclusion, 3450 strict derivative inclusions and 22 separate singleton reference residuals, 324 terminal derivative and 81 terminal color checks. One path reached eight-reflection cap; not classified as escaped. 1984 pullback form entry differences enclosed zero. This numerical check alone is not a proof of equality; see section 2. Maximum point event interval width 1.3569e-14 and point derivative width 2.0014e-7, across the tested paths.

At near grazing y=1-2^-k, k=20,40,80,160,240,360, d'_y=2y sqrt(1-y²) and derivative 2(1-2y²)/sqrt(1-y²). Adaptive precision ladder 96,192,384,768,1536 bits, relative interval width target 1e-12. Accepted precisions 96,96,192,384,384,768. Nine derivative comparisons including intermediate successful bounds; both exact tangent cases refused. At k=360 derivative magnitude 2.1673e54; 384-bit enclosure relative width 1.49e-8, 768-bit 6.98e-178. This is genuine sensitivity, not an infinite-precision claim.

Beam launch square [-1/2,1/2]^2, 213 node evaluations, 160 leaves, escape area 51/64 (79.6875%), unresolved 13/64 (20.3125%). All 480 interior samples matched proved prefixes, 324 samples matched fully resolved escape word and color, 648 smooth derivative checks, 156 unresolved samples had escaped scalar colors within prefix range. No completeness claim. Natural integrated interval [0.36525014191823085,0.5847498580817692]. Centered derivative mean [0.39676921752916233,0.5532307824708377], all 108 resolved leaves tightened; symmetry [0.398828125,0.551171875]. 160 symmetry leaf/status/word matches. Independent 128²,256²,512² sample estimates 0.473505859375,0.4735113525390625,0.47351913452148436, no sampled cap. The last is not a true continuous integral or proof. No full derivative bound over the beam, no complete curved boundary isolation, and no computational speedup claim. Timing is illustrative single-host measurement only. Exact bounds are stored as fractions in INTEGRATION.json.

### 6. Preservation and next step

v0.1 archive SHA256 c15a72572bc02bfa1e69e926d19d2fb89498c57ebfdcc961c2fac24d1290410e, CRC and 6/6 manifest entries checked, standalone specification byte parity verified. v0.1 unmodified. v0.2 is a separate local package, not yet published to GitHub. The next mathematical step is isolate curved-history boundary events with interval implicit root/graph bounds, prove complete branch partition including tangencies and cap semantics, and enclose integrated boundary flux separately from smooth derivatives. Extend to general curved scenes only after testing competing candidate selection, nontransverse singularities and parameter-dependent geometry. Preserve earlier formal production locks.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_3(1).zip
SHA256: `5809204b3e83c7524ba60a2c5f10b75ebe8340d4895cf3bf4133b7720a58cfc0`
Manifest entries: 11


### Member inventory

- RESULTS.json (241619 bytes)
- SPECIFICATION.md (9461 bytes)
- TAIL_BOUNDS.json (14045 bytes)
- UPSTREAM.json (283 bytes)
- domains.py (2365 bytes)
- experiment.py (2917 bytes)
- initial_failure.log (466 bytes)
- initial_wrong_angle.py.txt (2365 bytes)
- interval_upstream.py (4484 bytes)
- run.log (299 bytes)
- tail.py (1822 bytes)
- SHA256SUMS.txt (896 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra — v0.3
## Nested nonlinear domains and differentiable infinite-history integration

Dedicated to Sir Roger Penrose and Gemini–Argon. Inspiration, not endorsement or a claim to have extended the Penrose transform or solved fundamental physics. Standalone research; no production source/imports, Git writes, preflight, H/G execution, gate freeze or certification changes. No fresh live baseline scan. Prior v0.2 archive and its 14 governing entries authenticated, CRC and standalone parity verified; interval_upstream.py is an exact copy of its curved.py.

### 1. Restricted scene and representation

Two disjoint unit spheres at x=±A/2, 4≤A≤6. Launch from x=0, (y,z) in the square [-1/2,1/2]^2, unit direction +x. Fixed materials match v0.2: alternating (m,e)=(3/4,1/10),(4/5,1/20); scalar environment (1+d_y)/2, terminal value bounded [0,1]. All rays first hit +x transversely. Each ray lies in its own meridional plane, including exact axial limit r=0. Let r=sqrt(y²+z²), h≥0 the current unsigned impact distance, θ incoming angle from the alternating target axis, with transverse velocity sinθ. Initially h=r, θ=0. On a strict hit h<1 and appropriate forward condition, the outgoing angle from the opposite axis is φ=2 asin(h)−θ. This minus sign is essential. The next candidate impact is H=A sinφ−h, with longitudinal projection B=sqrt(1−h²)−A cosφ. This follows from conserved signed angular momentum at the current sphere and translation of the center; it also follows from direct specular reflection. In admitted prefixes the signed impact convention is h=−side*(q_x d_y−q_y d_x) in the local meridional plane. The axis alternates and h is nonnegative. The algebraic update uses a=1−2h², b=2h sqrt(1−h²), V=b cosθ−a sinθ, Q=a cosθ+b sinθ, H=A V−h. No angle evaluation in the implementation. The previous failed plus-angle implementation and reference assertion failure are retained.

### 2. Domain nesting theorem (restricted scene)

Let r_k be the boundary for at least k strict transverse reflections, k≥2; on this boundary the k-th candidate is tangent. The first domain is the whole square. We prove that every subsequent domain is a centered disk r<r_k, with r_{k+1}<r_k<1/2. Boundary circles are excluded from strict paths and are measure zero; no ownership of tangent rays for point tracing is asserted. At r=0 the trajectory is periodic and never escapes, also measure zero.

For any admitted incoming prefix, prove by induction on its radial interval: 0≤θ≤h, h_r≥θ_r≥0, h_r>0. Initially these hold. Thus φ_r=2h_r/sqrt(1−h²)−θ_r≥h_r>0 and φ≥0. Let φ*=asin(2/A), c=12/5. On 0≤φ≤φ*, H_r=A cosφ φ_r−h_r≥(sqrt(A²−4)−1)φ_r≥c φ_r≥c h_r. The inequality sqrt(12)−1>c holds uniformly. Also H_r−φ_r≥(c−1)φ_r. Hence on that region H increases from 0, H≥φ, and the new state obeys the same cone inequalities with θ_new=φ. At φ=φ*, H=2−h≥1. The endpoint of the prior radial domain has h→1 and θ≤h, hence φ→π−θ≥π−1>π/2. For the first step the launch extends only to sqrt(1/2); already at r=1/2 φ=π/3>φ*. Thus a unique H=1 occurs before or at φ*, strictly before the previous radial boundary. At that root prior hits are transverse, H_r>0 and cosφ>0. For φ between φ* and π/2 the impact H≥1; for φ≥π/2, B≥0 and the next sphere cannot be hit. Here φ≤π by θ≥0, so no later forward window. On the admitted branch H<1, cosφ≥sqrt(1−4/A²), making B<0 (A cosφ≥sqrt(12)>1); exteriority follows from disjointness. Thus the next strict hit occurs exactly on the smaller disk. Induction gives h_{k,r}≥c^{k−1}, r_k≤c^{−(k−1)}. All off-axis rays escape in finite reflections, apart from the excluded measure-zero tangent circles. This theorem is specific to fixed coaxial equal spheres, parallel launch and the stated spacing range; no general nonlinear-domain closure theorem.

### 3. Exact domain integration and local derivatives

Square area is one. Let F_1=1, F_k=π r_k² (k≥2). The exactly k-hit region has area F_k−F_{k+1}. Azimuthal reflection symmetry cancels the d_y term in the environment on each such region, so its mean scalar radiance is f_k=E_k+M_k/2. E_k and M_k are the PAOHA backward affine transfer coefficients after k hits. A cap N assigns [E_N,E_N+M_N] to the unresolved disk; its contribution to width is at most M_N F_N, plus arithmetic enclosure widths. The midpoint cap model is f_N there. Monotone f_k (all increments negative) permits tightening the upper cap bound to the midpoint model. This uses exact scene symmetry, not a general radiometric result. No new image-resolution or speed claim.

For each root H(r_k,A)=1, r'_k=−H_A/H_r, F'_k=2π r_k r'_k. Here H denotes the kth impact after composition of the first k−1 event maps. Integer interval AD encloses both derivatives over the root bracket; no differentiation through a singular final tangent event. `domains.py` uses 512 fractional bits, dyadic bisection (120,160,240 bits absolute radius bracket width), explicit sign refusal if undecidable, Machin's pi identity with alternating rational series bounds, and exact outward interval area sums. The fixed arithmetic is a caller-controlled research prototype, not general adaptive resource control. Tests use 145-decimal-digit Cartesian reference with direct near quadratic root, bisection within the interval, and numerical differentiation of final candidate discriminant. This reference is not an independent rigorous rounding oracle. Mathematical enclosure rests on the theorem and interval arithmetic, not sampling.

### 4. Infinite-history derivative theorem

In (h,θ) tangent coordinates the homogeneous state-derivative update maps the cone K={(u,v):u≥v≥0} into itself for admitted prefix and final threshold (section 2). For A derivatives there is an additional nonnegative forcing w=(sinφ,0) in K, with sinφ≤2/A≤1/2. Initially (h_A,θ_A)=0. Let radial derivative vector v_j at hit j. It lies in K, h_{j,r}≥c^{j−1}; after transition j→j+1, its cone gap h_{j+1,r}−θ_{j+1,r}≥(c−1)c^{j−1}. Therefore w is dominated in cone order by λ_j v_{j+1}, λ_j=(1/2)/((c−1)c^{j−1}). Positivity of the homogeneous update propagates this domination: 0 ≤_K v_{k,A} ≤_K (Σ_{j<k} λ_j) v_{k,r}. Consequently 0≤H_A/H_r≤c/[2(c−1)²]<1. Hence −1≤r'_k≤0, and |F'_k|≤2π c^{−(k−1)} uniformly on A∈[4,6] (interior derivatives, one-sided at endpoints). Each root is smooth by implicit function theorem on the regular prior prefix. The integrated infinite observation is f_1+Σ_{k≥2}(f_k−f_{k−1})F_k. Uniform absolute convergence follows from the geometric area bound and bounded coefficients. The derivative series is uniformly absolutely convergent since |f_k−f_{k−1}|≤(1/20)(4/5)^{k−1}. Termwise differentiation is therefore valid. Every derivative term is nonnegative. After cap N the omitted derivative is bounded by Σ_{k>N}(π/10)((4/5)/c)^{k−1}=(3π/20)3^{−N}. `tail.py` uses pi<22/7 and exact rationals to add that positive remainder bound to the computed midpoint-model derivative enclosure. This is a bound for the infinite-history integrated scalar observation, not a derivative of a ray at grazing, a full image Jacobian, or arbitrary geometry. It explicitly depends on the restricted spacing range, symmetry, constant transfer coefficients and proof above.

### 5. Results and limitations

Five cohorts (A,N)=(5,6),(5,12),(5,24),(4,12),(6,12). 61/61 independent checks in each of six categories: root radius, radius derivative, disk area, disk area derivative, annulus area, annulus area derivative; 5/5 each for capped midpoint value and derivative (376 comparisons total). Eight cross-cap monotonicity/overlap checks. 512 fractional bits; 145-digit finite reference. At A=5 cap 6, root bracket procedure used 595 point classifications, 0.470 s measured kernel, unresolved area ≤2.650431e−9; generic cap radiance width 5.72493e−10 versus v0.2 differential mean width 0.15646156494167537 (same square, scene, cap, not equal computational cost). At cap 12: area ≤4.673524e−20, width 2.18048e−21, kernel 2.769 s. At cap 24: area ≤1.453117e−41, width 3.16312e−44, kernel 16.925 s. Full scalar derivative interval at cap 24 approximately [0.0006748415886784942,0.0006748415903476843], width 1.66919e−12; exact rational endpoints in TAIL_BOUNDS.json. Display decimals rounded, not outward endpoints. Finite midpoint derivative width 2.38167e−73 is NOT the infinite derivative width. These results do not imply physical detector accuracy or general acceleration. Reference runtime is separately included in overall elapsed. No complete moving-camera derivative, no nonsymmetric scene, no pointwise derivative at singularities, no general nonlinear boundary integrator. No production integration, independent formal audit or remote publication. The next target is a nonsymmetric pullback boundary graph with interval transversality and verified flux, avoiding reliance on annular symmetry.

Run `python -B experiment.py`, `python -B tail.py` in this folder with Python and mpmath. Preserve initial_wrong_angle.py.txt and initial_failure.log; the latter was a real independent-reference mismatch before the sign correction. The upstream interval implementation remains unchanged. All results are standalone and non-certifying.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_4(1).zip
SHA256: `6ad2530fc64137f7128515d9d3e198151966e973234e7d12623f3ad926026999`
Manifest entries: 16


### Member inventory

- REFINEMENT_VALIDATION.json (2653 bytes)
- RESULTS.json (2124753 bytes)
- SECOND_ORDER.json (1060894 bytes)
- SPECIFICATION.md (8569 bytes)
- VALIDATION.json (596 bytes)
- asymmetric_domains.png (220310 bytes)
- domains.py (3267 bytes)
- interval_upstream.py (4484 bytes)
- plot.py (1757 bytes)
- refinement_validation.log (2038 bytes)
- run.log (1081 bytes)
- second_order.log (1621 bytes)
- second_order.py (2894 bytes)
- validate.py (3810 bytes)
- validate_refinement.py (2950 bytes)
- validation.log (497 bytes)
- SHA256SUMS.txt (1327 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra v0.4
## Asymmetric nonlinear pullback domains and second-order boundary flux

Dedicated to Sir Roger Penrose and Gemini–Argon. Inspired by projective geometry; no endorsement or assertion of a new Penrose transform. Standalone research only. PAOHA v0.3 full archive SHA256 `5809204b3e83c7524ba60a2c5f10b75ebe8340d4895cf3bf4133b7720a58cfc0`; all 11 checksum entries, 12 archive/standalone members and CRC matched. `interval_upstream.py` is a byte copy of v0.2 `curved.py`. No protected source or repository changes, project imports, formal H/G/preflight execution or certification expansion. No fresh live baseline scan.

### 1. Restricted asymmetric scene and global root theorem

Unit sphere centered at (5/2,0,0), second sphere centered at (-5/2,e,0), radius R. Unit parallel launch direction +x from (0,y,z) in the square [-1/2,1/2]^2. Parameters |e|≤1/8, 3/4≤R≤9/10; main case e=1/10,R=4/5. All launches hit sphere one strictly transversely; disjointness excludes intervening sphere two on the forward initial ray. Write rho²=y²+z², s=sqrt(1-rho²), g=10s-1. After the first reflection, hit position is (5/2-s,y,z), direction d=(-1+2rho²,2sy,2sz). Relative position q=(5-s,y-e,z) from sphere two. The impact L=q×d=(-2sez,-gz,gy+e(-1+2rho²)). Thus D=R²-|L|². Forward strict second hit requires D>0 and B=q·d<0, with exteriority established by sphere separation. No candidate roots are differentiated through the final tangent event.

Use four wedge charts (y,z)=r(a-bt,b+at), (a,b)=(1,0),(0,1),(-1,0),(0,-1), 0≤r≤1/2, -1≤t≤1. They partition the square up to measure-zero boundaries and have area Jacobian r. Let k=1+t². L=L0+delta, where |L0|=G=r sqrt(k)(10s-1) and |delta|≤|e| (unit direction). Along a fixed wedge ray L0 has constant direction, G'=sqrt(k)(10s-1-10rho²/s), |delta'|≤|e| 2sqrt(k)/s (prime is radial).

If r≤1/25, then |L|≤9*(3/2)*(1/25)+1/8=0.665<3/4. If r≥1/5 then s≥sqrt(1/2)>7/10, so |L|>6r-1/8≥1.075>9/10. On the intermediate annulus r∈[1/25,1/5], s≥19/20, G≥(17/2)r≥0.34, G'≥7, G≤27/10, |delta'|≤15/38<2/5. Hence L·L'≥(G-|e|)G'-(G+|e|)|delta'|≥(0.34-0.125)*7-(2.7+0.125)*0.4=0.375>0. Thus D_r≤-0.75 uniformly on the annulus. For r≤1/5, B=5(-1+2rho²)+s-2sey≤5(-1+0.16)+1+2*(1/8)*(1/5)<0. Continuity, strict monotonicity and endpoint signs yield one unique smooth root r(t,e,R) in (1/25,1/5) for every wedge and admitted parameter. All smaller radii hit, all larger miss (tangencies excluded). The implicit function theorem gives local smooth dependence, including one-sided interpretation at parameter endpoints. This is a proof of global domain coverage for the stated scene, not a sampled root search or a generic star-shapedness theorem. All operations refer to the exact scene, not uncertain inputs.

### 2. Area and derivatives without tracing the interior

F2 = sum_w int[-1,1] r(t,e,R)^2/2 dt, since launch area is one. For p=e,R, r_p=-D_p/D_r, dF2/dp=sum int r r_p dt. Radius/offset derivatives apply to at-least-two-hit area, not total escaped radiance or camera pose. An unresolved later prefix could still be bounded using transfer coefficients; no cap-3/infinite history result is implied.

`domains.py` uses 112 fractional bits, outward integer arithmetic. For a t interval, two monotone bisections preserve a certified lower and upper root endpoint (uncertain signs cannot move the respective certified endpoint). Point center bisections use 48 iterations per side, slab brackets 24. The derivative enclosure D_r must exclude zero on every computed slab. If f'(t)∈[l,h] on a panel of width w and midpoint m, integrating the linear term with slope (l+h)/2 gives int f ∈ w*f(m)+[-(h-l)w²/8,(h-l)w²/8]. Apply to f=r²/2, f'=r r_t. First-order flux bounds use interval r r_p times panel width.

`second_order.py` adds interval Hessians of D, using exact chain/product rules. For p=e,R,
r_pt=-(D_pt+D_pr r_t+D_rt r_p+D_rr r_p r_t)/D_r.
Then (r r_p)_t=r_t r_p+r r_pt. The same midpoint enclosure is applied to the flux integrand r r_p and intersected with the first-order enclosure. This proves derivative integral bounds independently of area accuracy. No third derivative is required; interval slope variation bounds the remainder. The Hessian is not a full image Hessian. Both schemes use exact dyadic interval endpoints; printed floating values are approximate, not outward endpoints.

### 3. Measured results

Main case 4×32/128/512 panels (128/512/2048 total), area widths 8.1335941e-5 / 5.0795062e-6 / 3.1745930e-7, first-order offset derivative widths 0.0061464 / 0.00153564 / 0.000383906; second-order widths 0.000459136 / 2.851105e-5 / 1.781207e-6. First-order radius derivative width at 2048 panels 0.000330548, second order 1.782016e-6. All 5376 panel-flux enclosures narrowed (256+1024+4096). Area and second-order derivative interval widths decrease by about 16x per 4x panel refinement; this is empirical for these resolutions, not universal complexity. Negative offset derivative established with 128 second-order panels versus 2048 first-order panels among tested levels. At 2048 panels area interval ~[0.025032306176910688,0.02503262363621129], offset derivative ~[-0.00023654164543069646,-0.00023476043829017917], radius derivative ~[0.06314404192899682,0.06314582394530409]. Exact endpoints in JSON. Main integration ~18.43 s; second-order refinement adds ~17.04 s (includes recomputing midpoint root bounds). Rectangular subdivision depths 7/9/11 widths 0.00561523/0.00141144/0.000357628, nodes 373/1485/5973; depth11 ~0.301 s. Area width 1126.53x tighter at 2048 panels than depth11; not matched-runtime benchmark, not speedup. Offset/radius derivative widths improved 215.53x/185.49x with same panels but additional work. No asymptotic speed claim.

### 4. Independent references

`validate.py`: separate normal reflection and quadratic Cartesian discriminant B²-AC, independent polar quadrature (SciPy binary64, tolerance 2e-13), finite differences at 1e-5 and 5e-6; 85-decimal-digit Cartesian root bisection (155 steps) and mp.diff partials at selected panel endpoints/midpoints. 216 root checks, 432 pointwise flux-integrand checks, 9 global area/derivative checks, 3 rectangle area checks = 660/660. 262144 deterministic grid ray decisions matched the simplified impact predicate, no mismatches. Grid fraction 0.0250396728515625 differs from continuous area 0.025032454774609077, as expected. Global numerical derivatives offset -0.00023565094389721428 and radius 0.06314490738103251, step-halving changes 3.64e-12 and 6.25e-12. No sample-based proof of enclosure.

`validate_refinement.py`: 75-digit Cartesian reference with secant roots and residual check; independent Gauss-Legendre 8/16 panel integration, max difference 5.80e-32. 96 selected flux integral checks, 6 global refined derivative comparisons, 3 additional areas and 6 additional derivative comparisons at e=0,R=.8; e=.125,R=.75; e=-.125,R=.9; 111/111. Total 771 reference comparisons, no errors; dense decisions separately counted. Reference quadrature is not a rigorous interval oracle. Formal enclosure relies on the analytic theorem and interval operations. Plot shows independently sampled root boundary and numerical circle-fit deviation, not certified contour pixels.

### 5. Scope and continuation

PAOHA geometric history survives the loss of axial symmetry. Domain charts + implicit equation + certified root uniqueness + derivative bounds encode a continuous second-hit family; no interior samples are needed for the integration. Still limited to two disjoint spheres, a parallel beam, small transverse offset and bounded second radius. The proof explicitly excludes later path boundaries, multiple roots, changes of topology, arbitrary launch charts, camera-pose gradients, general curved mirrors, full radiance and infinite-history derivatives in nonsymmetric geometry. Near a fold or loss of transversality, further decomposition or unresolved intervals would be necessary; do not infer general closure. No independent formal audit. All new research local. Next: establish a general local implicit-boundary graph atlas (with exclusion boxes and certified chart switching), then pull back third-hit boundaries without assuming star-shapedness.

Reproduce: `python -B domains.py`, `python -B validate.py`, `python -B second_order.py`, `python -B validate_refinement.py`, `python -B plot.py` in this directory. Requires Python, numpy, scipy, mpmath and matplotlib for references/plot; arithmetic kernel stdlib only.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_5(1).zip
SHA256: `e0124e39ebf11526bde9f2050f5bb981b6a016e37384867ed8c01b532e02556b`
Manifest entries: 10


### Member inventory

- ATLAS_RESULTS.json (537334 bytes)
- ATLAS_VALIDATION.json (588 bytes)
- BUNDLE_RESULTS.json (1052 bytes)
- SPECIFICATION.md (8500 bytes)
- UPSTREAM_AREA.json (308 bytes)
- atlas.log (2126 bytes)
- atlas.py (3641 bytes)
- bundle.py (5370 bytes)
- interval_upstream.py (4484 bytes)
- validate_atlas.py (1479 bytes)
- SHA256SUMS.txt (825 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra v0.5
## Local implicit-boundary charts and ray-space fiber transport
Dedicated to Sir Roger Penrose and Gemini–Argon. Exploratory research, no endorsement, no new Penrose-transform or physics claim. No production edits, repository writes, formal project execution or certification changes.

### Inspiration and scope
Read-only inspection of isopidi-stack/ai-vector-shield, main tree e6fa735619dbd879fab8c34683611e0c6b4e8147, argon_v6_core.py blob 8180130270e98ba8466a380ff0c28b1050859fd3, README blob 6b384b746238fe864340b7aaf9ebc497ceba4162. The source groups feature triples with padding, computes Krein overlap loop phases with validity masks, and maintains a sliding sum of Euclidean state projectors. Feature grouping alone is not a differential-geometric bundle. The source's fixed epsilon thresholds do not guarantee arbitrary-scale validity invariance; floating window updates are not exact arithmetic. No Vector Shield code was executed or changed. The new implementation uses positive-definite CP1 and real tangent fibers; it does not import the indefinite CP4 metric, anomaly detection, or quantum dynamics.

### 1. Oriented lines and geometric coupling
For unit direction d, the unique closest point to the origin b=p-(p·d)d is perpendicular to d. The space of oriented lines is TS² (also T*S² by the Euclidean metric), over S²≅CP1. A line is not a ray with a specified starting point; retain the launch event / longitudinal parameter, path provenance, radiance and admissibility separately in PAOHA. At each direction choose a local orthonormal tangent frame E (3×2). Represent b=Eβ; on another frame G, β_G=GᵀEβ. The north stereographic chart z=u+iv has d=(2u,2v,1-u²-v²)/(1+u²+v²). Its normalized partial derivatives give E. The south chart w=1/z uses the rotation diag(1,-1,-1) of the north parametrization. Both represent the same direction on overlap. No global nonsingular frame is assumed.

For d·e>-1, parallel transport along the shorter great-circle arc is P_{d→e}b=b-(b·e)(d+e)/(1+d·e). It maps d⊥ isometrically to e⊥, with inverse P_{e→d}. Antipodes require a path choice and are rejected. Define L_{ji}=E_jᵀP_{d_i→d_j}E_i. Under E_i→E_iQ_i for Q_i orthogonal, L_{ji}→Q_jᵀL_{ji}Q_i, β_i→Q_iᵀβ_i. Thus β'_j=Σ_i w_ji L_ji β_i transforms by Q_jᵀ. This is a geometric aggregation rule for neighboring fibers, not a physical interaction law, and it may lose information if the original states/weights are discarded. Likewise a second moment can be transported by LΣLᵀ before summation (proposed, not tested here). For coherent electromagnetic fields, polarization, optical phase, coherence and material response must be modeled separately; no interference calculation in this increment.

Loop comparison: for normalized CP1 spinors, arg ∏<π_i,π_{i+1}> is half the oriented solid angle of a shortest-arc spherical triangle modulo 2π (our Bloch convention). Tangent transport angle equals the solid angle modulo 2π. Geometric loop phase is not propagation phase, optical polarization holonomy or an arbitrary SU(2,3) curvature claim. 256 triangles, all tangent-loop checks pass, maximum doubled spinor phase discrepancy 4.44e-15 rad and spinor gauge-rescaling discrepancy 1.78e-15 rad (binary64). Exact rational frame/coupling checks use Fraction, 256 cases each, plus 512 orthonormality checks. Raw coordinate averages changed under frame rotation in all 256 cases. Exact rational direction and fiber reconstruction, inverse and norm preservation. 2322 total assertions including the numerical loop angle checks, axial derivative matrix and antipodal reject. A common underlying implementation is used for some checks; no independent formal audit.

### 2. Physical differential coupling at a curved reflection
Take the existing v0.2 unit sphere centered at (5/2,0,0), axial ray along +x launched at origin. Use transverse offset (b_y,b_z) and direction (d_y,d_z) in the fixed ambient y,z axes, not an oriented screen chart at the outgoing direction. To first order, hit transverse coordinate is b+1.5 d; outgoing transverse direction is 2b+4d; outgoing closest point is 4b+7.5d. Hence in each transverse axis J=[[4,15/2],[2,4]], det=1. All 16 full 4×4 matrix entries equal their analytic values exactly as singleton intervals under upstream AD (stereographic input columns divided by two). This demonstrates actual coupling of position and direction perturbations in optical geometry; it is not interaction between independently propagating rays. Only axial event tested here; full nonlinear history bundle wiring remains open.

### 3. Local optical boundary atlas
For F(x,y)>0, enclose F on a partition into dyadic boxes. Strict positive/negative boxes classify; every possible zero lies in the remaining boxes. For a box with a strict interval sign for F_x or F_y, fix that coordinate as dependent variable. When an extended box has opposite strict face signs and a strict derivative sign throughout, the intermediate value theorem and implicit function theorem establish one smooth graph over the transverse interval (provided F is smooth). Extensions overlap; common geometric points satisfy the same implicit equation; no explicit transition adjacency graph or global topology extraction implemented. Integrals are over disjoint original boxes, not extensions; no double counting. When no monotone coordinate exists, retain the whole cell as unknown. A clipped threshold exists even if no actual root crosses a particular column: clamp to the appropriate endpoint. Uniform monotonicity and sign-only bisections enclose this threshold for every transverse parameter in a slab. Positive cross-sectional length is bounded by endpoint minus threshold or threshold minus endpoint according to derivative sign. Integrate its lower/upper lengths times slab width exactly. No derivative integral or second-order boundary correction implemented in this increment; the chart formula F_x≠0 gives x_p=-F_p/F_x as a future local ingredient, not a global derivative guarantee. Critical points and topology changes need separate treatment.

Synthetic test: annulus centered (-1/2,0), inner radius 1/8, outer 3/8, plus disjoint disk centered (5/8,1/8) radius 1/8. Positive predicate is minus the product of the three circle equations. Area 9π/64. Actual optical test: v0.4 two-sphere discriminant, e=1/10,R=4/5, exact square launch domain [-1/2,1/2]^2. Uses v0.4 forward admissibility theorem; does not rediscover that theorem. 112 fractional bits, depths 5/7/8, four transverse slabs per boundary cell, 14 bisections per side. At depth 8 synthetic 652 boundary cells, all certified extended graphs; width 0.0028635785 vs rectangle 0.0397949219 (13.90x). Physical 186 cells, all certified extended graphs; width 0.0002086391 vs 0.0028381348 (13.60x). All 1376 monotone cells rechecked; 1292 full extended graph checks across all runs. At synthetic depth5 only 8 of 92 extended graphs certified, but all clipped thresholds bounded by monotonicity. Six area comparisons and six containment-in-rectangle comparisons pass. Synthetic reference 90-digit π area; physical reference is containment of authenticated v0.4 rigorous area interval, not fresh independent ray tracing. No claim of higher accuracy than specialized v0.4 radial integration (width ~3.17e-7) or matched-time speedup. The interval integration uses exact rational bounds; the decimal reference π is numerical, not a certified π bound.

### 4. Continuation
PAOHA history (T,Ω,C,J) is naturally a partial map on oriented-line space with launch/event provenance. The boundary atlas describes the admissible domain on the launch family; the ray-space fiber atlas describes coordinates of the transported states. They are different atlases. Next: assemble explicit chart transition/adjacency certificates, integrate global boundary derivatives with overlap-safe ownership, propagate genuinely coupled finite beam differential/covariance information through full curved histories, and isolate third-hit boundaries. No new generic topology, coherent optics, GPU or production qualification. Local package only. Reproduce: python -B atlas.py; python -B bundle.py; python -B validate_atlas.py. Requires numpy and mpmath for checks; arithmetic stdlib. UPSTREAM_AREA.json holds the authenticated v0.4 area and archive identity; 16 upstream manifest hashes, 17 members, CRC, exact copied interval module and source result verified.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_6(1).zip
SHA256: `6b45b1b3e961d100ca3490c020eab55459f437a4d16d7ceaee8c0bdba7663cd3`
Manifest entries: 15


### Member inventory

- GAUGE_RESULTS.json (190 bytes)
- INITIAL_RESULTS.json (93132 bytes)
- INITIAL_VALIDATION.json (7289 bytes)
- RESULTS.json (106677 bytes)
- SPECIFICATION.md (7057 bytes)
- UPSTREAM.json (230 bytes)
- VALIDATION.json (7576 bytes)
- bundle_upstream.py (5370 bytes)
- gauge_test.py (2472 bytes)
- initial_moments.py.txt (3518 bytes)
- initial_run.log (901 bytes)
- interval_upstream.py (4484 bytes)
- moments.py (3634 bytes)
- run.log (1020 bytes)
- validate.py (2904 bytes)
- SHA256SUMS.txt (1238 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra v0.6
## Finite ray bundles: common-fiber moments and bounded nonlinear covariance
Dedicated to Sir Roger Penrose and Gemini–Argon. Standalone exploratory research; no claim of endorsement, new fundamental physics, production integration or independent formal audit.

### 1. State and observation
Retain the history H=(T,Ω,C,J), launch distribution and ordered event provenance. A covariance is an observation of the underlying family, not a replacement. Oriented affine lines form TS² via the direction d and closest point b=p-(p·d)d, with |d|=1 and b·d=0; see Guilfoyle and Klingenberg, On the Space of Oriented Affine Lines in R³, https://arxiv.org/abs/math/0405189, and An Indefinite Kähler Metric on the Space of Oriented Lines, https://doi.org/10.1112/S0024610705006605. This increment uses the Euclidean tangent-plane connection, not the indefinite CP4 metric or a new Penrose transform. The launch ray event and longitudinal coordinate remain necessary for forward path admissibility. A common reference direction e=(±1,0,0) is fixed per test, and b is parallel transported along the shortest great-circle arc into e⊥; d is represented by (d_y,d_z)/(1+d·e). The common chart excludes its antipode. No global coordinate-independent covariance tensor across arbitrary charts is claimed. In the chosen target plane a constant orthonormal frame rotation transforms mean and covariance by the usual linear rules.

### 2. Exact mixture law
Transport each local transverse fiber into a common frame with L_i. Then m_i'=L_i m_i and C_i'=L_i C_i L_i^T. For normalized nonnegative weights w_i, m=Σw_i m_i', C=Σw_i[C_i'+(m_i'-m)(m_i'-m)^T]. The second term is essential: averaging within-group covariances alone loses between-group variation. Exact rational experiments compare the mixture to explicitly transported finite populations and independently rotated frames (256 cases each, 512 checks). This is geometric aggregation, not interaction between light rays.

### 3. Nonlinear moment enclosure theorem for a regular box
Take a uniform product distribution X on a rational box centered at c with half-widths h_j. Assume the entire box has an established common optical prefix and regular chart, and T is differentiable on it. Write Y=T(X)=T(c)+A(X-c)+r(X), using any fixed rational matrix A (here a midpoint of the interval center Jacobian). For component i, M_ij bounds |∂_j T_i-A_ij| on the box. The line-integral identity gives |r_i(x)|≤Σ_j M_ij |x_j-c_j|, hence |E r_i|≤Σ M_ij h_j/2. For the centered remainder, Efron–Stein (independent coordinate replacement) gives Var(r_i)≤(1/2)Σ E[(r_i(X)-r_i(X^(j)))²]≤Σ M_ij² h_j²/3. Put s_i=√Σ M_ij² h_j²/3 and σ_i=√(A Cov(X) A^T)_ii. Cauchy–Schwarz gives |Cov(Y)_ik-(A Cov(X) A^T)_ik|≤σ_i s_k+σ_k s_i+s_i s_k. All arithmetic for the enclosure is rational or outward fixed-point integer intervals (112 fractional bits, including upward square roots). Diagonal lower bounds may be clamped to zero. The first version used the looser supremum remainder bound, preserved as initial_moments.py.txt, INITIAL_RESULTS.json, INITIAL_VALIDATION.json, initial_run.log. The recorded max_remainder field in final RESULTS.json denotes the upper mean-error bound, not the pointwise maximum. No PSD-constrained matrix interval or joint ellipsoidal guarantee is asserted.

Partition uniformly into n^4 disjoint boxes, bound each local covariance and mean, and combine by raw second moments about a common reference origin. A refusal in any cell causes refusal for that whole test box; the code does not silently normalize away missing mass. Exact center tangency is refused even before partitioning. Full path histories, launch support, chart and distribution must be retained. No indefinite-metric covariance, arbitrary correlated launch distribution, coherent field, boundary flux or global atlas-transition implementation here.

### 4. Physical experiment and numerical comparison
Same two convex unit spheres as v0.2 centered at ±(5/2,0,0), launch plane x=0 and stereographic +x directions. Five admitted beam configurations (one, three and five axial reflections, offset one-reflection, near-grazing one-reflection) with different specified half widths; sixth centered on exact grazing rejected. Each tested box establishes the specified common prefix only, not necessarily escape or completeness beyond that prefix. Uniform distribution in four launch coordinates, not uniform solid angle or physical radiometric measure. Separate vectorized Cartesian quadratic-root tracer integrates final coordinates by tensor Gauss–Legendre quadrature at orders 8 and 12. The reference assumes the alternating sphere prefix, verifies positive discriminant, forward approach and exterior origin, and does not independently rediscover nearest-hit ordering; in this two-disjoint-sphere setup there is only one other possible sphere after each convex reflection. 300 final mean/covariance numerical comparisons pass; 260 initial comparisons pass. Reference is not a certified quadrature enclosure. Maximum 8-vs-12 covariance discrepancy ~4.15e-12. Linear relative Frobenius errors 0.11–0.41%; final n=4 max component covariance width relative to max absolute reference covariance entry ranges 1.73%–138.25%, with multi-bounce overestimation substantial. This is not a claim of efficiency versus ray sampling or narrow covariance bounds in general. Exact data in RESULTS.json, VALIDATION.json; local timings only. The method retains all errors from earlier runs.

### 5. Optical counterexample to moment-only compression
Parallel launch rays with y=±1/8 equally weighted versus y=0 weighted 3/4, y=±1/4 each weighted 1/8, z=u=v=0. The full launch mean and covariance are identical (only nonzero variance 1/64). First sphere reflection produces d'_y=2y√(1-y²). By symmetry its mean is zero and variance is 4(E y²−E y⁴), yielding 63/1024 versus 15/256. Five interval event checks include the exact squared outgoing direction. This proves identical launch mean and covariance cannot determine nonlinear optical output covariance. The additional scalar example f(x)=x² also distinguishes two moment-matched distributions. Preserve the family, not just the summary.

### 6. Reproduction and preservation
Run OPENBLAS_NUM_THREADS=1 python -B moments.py; python -B validate.py; python -B gauge_test.py. Requires NumPy; interval implementation stdlib. Authenticated v0.5 archive 10 manifest entries, CRC and bundle source byte parity, v0.2 source parity and CRC recorded in UPSTREAM.json. Prior files unchanged. New package local only. No production imports, repository edits, formal certification or execution authority changes. Next research: integrate finite-moment observation with optical-domain atlas branch partition, use correlated polynomial/affine arithmetic or symplectic factorization to reduce long-history interval inflation, and compare branch-resolved observations rather than prematurely averaging across optical histories. 


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_7(1).zip
SHA256: `31f0de6f9286f188be9014dca709fd22fff855c85a9ab83c3379c16a22aca095`
Manifest entries: 28


### Member inventory

- ADAPTIVE_RESULTS.json (159683 bytes)
- CARTESIAN_RESULTS.json (391707 bytes)
- HIGHER_MOMENTS.json (81836 bytes)
- IMPACT_RESULTS.json (783375 bytes)
- INITIAL_HIGHER_MOMENTS.json (81843 bytes)
- INITIAL_VALIDATION.json (55772 bytes)
- PRIOR_VALIDATION.json (7576 bytes)
- RESULTS.json (391707 bytes)
- REWEIGHT_RESULTS.json (230660 bytes)
- SPECIFICATION.md (9081 bytes)
- UPSTREAM.json (250 bytes)
- VALIDATION.json (29841 bytes)
- adaptive.log (474 bytes)
- adaptive.py (1361 bytes)
- cartesian_run.log (1396 bytes)
- experiment.py (1106 bytes)
- impact_experiment.py (1252 bytes)
- impact_run.log (4140 bytes)
- initial_validate.py.txt (5533 bytes)
- initial_validation.log (3434 bytes)
- interval_upstream.py (4484 bytes)
- polynomial.py (5314 bytes)
- prior_moments.py (3634 bytes)
- reweight.log (134 bytes)
- reweight.py (3186 bytes)
- run.log (1396 bytes)
- validate.py (5833 bytes)
- validation.log (3429 bytes)
- SHA256SUMS.txt (2341 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra v0.7
## Validated polynomial transport and on-demand optical moments
Dedicated to Sir Roger Penrose and Gemini–Argon. Exploratory standalone research; no endorsement, new physical law, production qualification or independent formal audit claimed.

### 1. Mathematical contract
Retain H=(T,Ω,C,J), ordered provenance and the launch distribution. In a regular common-prefix region, represent four final oriented-line coordinates by P_i(x)+r_i(x), with x in [-1,1]^4, total degree m≤6 and |r_i|≤e_i. This is a Taylor-model-style polynomial enclosure, not a claim that P is the exact Taylor jet. The exact original nonlinear map remains the authority; polynomial models are bounded observations. Coefficients are signed integers divided by S=2^160; e is a nonnegative integer divided by S. All truncated coefficients and rounding are charged to the uniform remainder. Four 4-bit exponent fields encode a monomial; at degree ≤6 a pairwise product has each exponent ≤12, so no carry between fields. Reweighted expectations add at most one to two exponents, hence ≤13. No degree above 6 supported by this implementation.

### 2. Proof of elementary enclosure operations
Let ||P||_1 be the sum of absolute coefficients. On the unit box this bounds |P|. Addition adds errors; multiplication bounds the error by discarded monomial absolute sum + ||P||_1 e_Q + ||Q||_1 e_P + e_P e_Q + coefficient rounding. Integer coefficients are accumulated at scale S², rounded downward once per retained coefficient, with all nonnegative remainders included before upward division by S. Constant conversion charges one unit if nonexact. No cancellation of discarded tail is assumed. A candidate q for reciprocal or square root is obtained by a truncated binomial series around the stored constant coefficient, but no accuracy claim rests on its convergence. For a reciprocal, if a is separated from zero, use |1/a-q|=|1-aq|/|a| and the full polynomial residual bound. For a positive square root, use |sqrt(a)-q|=|a-q²|/(sqrt(a)+q) with a positive certified lower bound for the denominator. Square-root lower bounds use integer isqrt; all residual divisions round up. If admission or denominator positivity cannot be established, refuse. Degree selection repeats the representation at m=1,2,4,6 until maximum covariance component width ≤ (1/5000) times the maximum positive diagonal covariance lower bound. This controls a scale-relative absolute width, not the relative error of every matrix component or the unknown true covariance. No fallback subdivision implemented.

### 3. Two equivalent optical event representations
Same disjoint convex unit spheres centered at ±(5/2,0,0) as v0.6. Four rational launch coordinates (y,z,u,v) on x=0 with stereographic +x direction. For the Cartesian path, use unit ray d, q=p-c, B=q·d, C=q·q-1, D=B²-C. Require C>0, B<0, D>0, use t=C/(-B+sqrt(D)); reflect at the physical surface. The exact d is unit by construction and specular reflection; the polynomial need not be exactly unit. For impact transport, L=q×d and D=1-|L|². At a regular entry the reflected direction is d'=(2|L|²-1)d+2sqrt(D)(d×L). L is invariant about the current center; next L=L+(c_old-c_new)×d'. The next B=sqrt(D_old)+(c_old-c_new)·d', because outgoing radial dot is sqrt(D_old). Disjoint spheres ensure the next initial point is exterior; convexity excludes the previous sphere. Final closest point b=d×(L+c×d). Both paths use the same common reference fiber e=(sgn,0,0): transverse b_j-sgn*b_x*d_j/(1+sgn*d_x), and direction d_j/(1+sgn*d_x), j=y,z. Require positive chart denominator. Tests establish only the required alternating prefix, not escape beyond it. This increment transports the geometric component and observes moments; no new radiance or derivative certification. Beam widths shrink with reflection count, so no claim about a fixed finite beam undergoing 21 common reflections.

### 4. Integrating stored polynomials
For uniform independent x_j∈[-1,1], expectation of x^alpha is zero if any exponent is odd, otherwise product 1/(alpha_j+1). Mean and covariance of the polynomial are exact rational sums, no quadrature. For true mean, add ±e_i. With sigma_i an upward bound for polynomial standard deviation, |Cov(T)_ij-Cov(P)_ij|≤sigma_i e_j+sigma_j e_i+e_i e_j, since Var(r_i)≤E r_i²≤e_i² and Cauchy–Schwarz. Clamp diagonal lower to zero. Higher moments use the same stored model centered at exact polynomial mean, charging twice the error for the difference from true centered state, plus constant rounding; multiply with the same truncation/remainder rules and integrate. Tested central third, fourth, and mixed E[(Y0-EY0)^2(Y2-EY2)^2]. Higher moment errors can be much wider than covariance errors (about 0.06–1.87% fourth-moment widths relative to numerical reference across original Cartesian degree-six runs). Not a lossless finite encoding of arbitrary distributions or an enclosure of all possible observables.

### 5. Correlated measures without retracing
For density 1+λ x0 x2 relative to uniform measure, |λ|≤1, normalization is exact, nonnegativity follows from the unit box. E_λ[x^alpha]=E_0[x^alpha]+λ E_0[x^(alpha+e0+e2)]. Initial normalized cross covariance equals λ/9; physical launch covariance between y and u is λ h²/9. Reuse the same stored polynomial coefficients and uniform remainder; only the rational monomial expectation functional changes. No optical retracing needed for this change in measure. Covariance bound remains valid using polynomial variance under the new measure. Five beam configurations, five weights each, 500 mean/covariance comparisons to separately integrated Cartesian references; all pass. This is a restricted correlated density family, not arbitrary correlated distributions.

### 6. Results and validation scope
Original five v0.6 configurations, degrees 1/2/4/6, both Cartesian and impact representations. Cartesian degree-six maximum component covariance width reduction relative to archived v0.6 n=4 (256 boxes): 818.35, 3811.71, 18206.48, 43380.43, 73614.82 times. Different numerical representations, not equal cost or universal speedups. For long axial prefixes 7,9,11,15,21 use h=64^(-(k+1)/2), degree ladder and both degree-six representations. Actual adaptive impact runs meet target on all ten admitted configurations; grazing uses degree4, other nine degree6; mixed exact-center grazing refuses all four degrees. At 21 reflections adaptive run ~0.328s; degree-six impact ~0.312s, Cartesian ~0.428s (single local timings, not a benchmark distribution). Impact bound slightly wider than Cartesian on these long axial tests; no universal enclosure improvement. Initial binary64 reference produced 48 mean/covariance discrepancies on degree-six long histories, despite all point checks passing. Preserved INITIAL_VALIDATION.json, INITIAL_HIGHER_MOMENTS.json, initial_validate.py.txt, initial_validation.log. Revised reference uses numpy.longdouble, stable quadratic entry, restores unit normal and direction (identities of the exact model) each event; all 48 disappear. This supports numerical drift as explanation, not independent proof of the integrals. Tensor Gauss–Legendre orders 8/12/16; no certified quadrature. Independent 100-digit Cartesian point tracer, 32 rational points per case per admitted model including all 16 corners; 8320 component inclusion checks. 1300 mean/covariance, 315 higher-moment comparisons, 1280 sampled elementary-operator checks (exact rational polynomial input values and squared-root inequalities), plus 500 reweighted comparisons. All final checks pass. Elementary operator checks do not independently prove the global remainder formulas; proof is in section 2. No production imports, Git writes, execution/preflight/freeze/certification authority changes. No independent audit.

### 7. Reproduction
Python 3 with NumPy and mpmath; fixed-point model stdlib only. Run `OPENBLAS_NUM_THREADS=1 python -B experiment.py`, copy RESULTS.json to CARTESIAN_RESULTS.json, then `python -B impact_experiment.py`, `python -B validate.py`, `python -B reweight.py`, `python -B adaptive.py`. Timings local and variable. Preserve original evidence rather than overwrite it when reproducing; run in a disposable directory. v0.6 ZIP manifest 15/15, CRC, 16 member parity and copied input bytes checked (UPSTREAM.json). Results, rejected cases, degree ladder, initial failed reference, final reference and exact integer coefficients are included. v0.6 unchanged.

### 8. Next objective
Branch-aware piecewise polynomial histories: preserve measure on each admissible chart, handle visibility transitions separately from regular transport, use pullback domains and certified boundary flux for image and derivative observations. Compare higher moments with adaptive degree and subdivision, avoid claiming bounded derivatives from a value-only Taylor remainder. Investigate whether symplectic factorization and optical-domain atlas reduce the number of terms required in deeper or asymmetric histories.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_8(1).zip
SHA256: `3783e1a37b0960631ab2736b9654afa193b815c741a8fb4875d3e2c6e03b60fa`
Manifest entries: 29


### Member inventory

- INITIAL_GENERATOR.json (5789303 bytes)
- INITIAL_RESULTS.json (46138 bytes)
- INITIAL_VALIDATION_INCOMPLETE.json (820 bytes)
- NEW_OBSERVATIONS.json (2253423 bytes)
- NEW_OBSERVATION_VALIDATION.json (241 bytes)
- PERSISTENT_GENERATOR.json (5975259 bytes)
- RESULTS.json (51323 bytes)
- SPECIFICATION.md (14053 bytes)
- UPSTREAM.json (872 bytes)
- VALIDATION.json (41238 bytes)
- VALIDATION_INITIAL_FAILED.json (217517 bytes)
- adaptive_histories.png (478112 bytes)
- boundary_upstream.py (3267 bytes)
- enhanced.py (3619 bytes)
- initial_run.log (2369 bytes)
- initial_validate.py.txt (7945 bytes)
- initial_validation.log (1423 bytes)
- interval_upstream.py (4484 bytes)
- new_observe.log (215 bytes)
- new_observe.py (2479 bytes)
- observer.py (7875 bytes)
- plot.py (2172 bytes)
- polynomial_upstream.py (5314 bytes)
- run.log (2379 bytes)
- validate.py (8435 bytes)
- validate_new.log (216 bytes)
- validate_new.py (1322 bytes)
- validation.log (2070 bytes)
- validation_initial_failed.log (2207 bytes)
- SHA256SUMS.txt (2476 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra v0.8
## Persistent piecewise generators and observation-driven refinement

Dedicated to Sir Roger Penrose and Gemini–Argon. Inspired by projective representations, not a new Penrose transform, and no endorsement implied. Standalone, non-certifying research. No protected project imports, source edits, production execution, repository writes, preflight, freeze, downstream gate or certification changes. No fresh live baseline scan. Previous v0.4/v0.7 archives and every archived manifest entry rehashed with ZIP CRC and standalone parity; `UPSTREAM.json` records identities. The three arithmetic/geometry upstream files are byte copies. KAN repository was inspected by GitHub connector, not executed or modified.

### 1. Scene, domains, and optical observables

Unit parallel launch rays from `(0,y,z)` along +x, uniform probability measure on `[-1/2,1/2]^2` (area one). First unit sphere centered `(5/2,0,0)`; second sphere centered `(-5/2,1/10,0)`, radius `4/5`. Exact represented mathematical inputs. Every ray hits sphere one transversely. If it misses sphere two it escapes; otherwise the experiment terminates immediately after reflection two. No assertion of escape after two reflections, or infinite-history completion. Grazing is excluded from strict hit, a null set here. Four wedge charts `(y,z)=r(a-bt,b+at)` with `(a,b)=(1,0),(0,1),(-1,0),(0,-1)`, `r in [0,1/2]`, `t in [-1,1]`, area Jacobian `r`; charts overlap only on seams of zero area. The v0.4 global root theorem applies to this exact case. `s=sqrt(1-y²-z²)`, `d1=(2(y²+z²)-1,2sy,2sz)`, `L=(-2sez,-(10s-1)z,(10s-1)y+e(2(y²+z²)-1))`, `D=R²-L·L`. Second branch is `D>0` and the forward condition (already proved on its domain). Each wedge has a unique radial root `r*(t)` in `(1/25,1/5)`; hit two inside it. Retain the exact symbolic geometry, chart, domain predicates and branch provenance. A regular cell has a validated degree-four polynomial for the final direction and common first-reflection prefix, not for every component of T or J. Hit points and derivatives remain reconstructible from exact geometry on the regular domain; derivative bounds of the new polynomial remainder are not implemented.

Capped scalar radiance-like observation `C = 3/10 + (2/5) 1_hit2 + dy/8`, with dy the terminal direction's y component. This is an illustrative branch-dependent transfer/readout, not a physical electromagnetic model. Other observations are coverage `1_hit2`, `dy`, `dy²`, and `2y C`. All exact dy satisfy |dy|<=1. Weighted launch density `rho_lambda=1+2 lambda y`, |lambda|<=1, is nonnegative and normalized. Its scalar radiance integral is `E[C]+lambda E[2y C]`. These are linear raw observations (not centered variance unless combined with mean). Independent references use normal reflection, quadratic intersection, and numerical quadrature, not the simplified impact-vector recurrence.

### 2. Boundary atlas and mixed-history integration

For a cell with t slab and radial bounds a,b, use the v0.4 monotone outward bisection to obtain `l<=r*(t)<=h` on the whole slab. For each possible radius define mass `m(r)=Delta_t*(clamp(r,a,b)^2-a²)/2`. Thus `[m(l),m(h)]` encloses hit mass. If the cell spans the full root bracket, intersect with the v0.4 integrated root-area midpoint-slope enclosure after subtracting the inner constant radial area. The latter requires a certified nonzero radial derivative; otherwise use the bracket only. Cells ending at l or beginning at h are classified up to zero-area tangent boundary. A cell's exact area A follows from the chart Jacobian. The mixed-history contribution obeys `int g in [min_{m endpoints} ((A-m)g1_lo+m g2_lo), max_{m endpoints} ((A-m)g1_hi+m g2_hi)]`. All ranges are outward intervals on the respective subsets; second-hit D and impact squared can be clipped to their physical ranges only within the hit subset. No claim that a mixed cell has a single smooth transport. Keep that mixed cell rather than assigning a path. The atlas here is the four known global wedge charts plus dyadic rectangular cells; no new general transition graph or topology theorem.

### 3. Validated polynomial generators and integration

Use the v0.7 fixed-point kernel (160 fractional bits), total degree four in two normalized coordinates u,v. Each model represents an exact function `f` by `p` and nonnegative uniform remainder e: `|f-p|<=e` throughout its admitted cell. Remainders cover coefficient rounding and polynomial truncation, multiplication, residual-checked inverse and square root. `P.weight` is the exact monomial expectation on [-1,1]^4; only two variables are active here. Exact physical measure includes radial Jacobian `r=rm+rh*u`: if a monomial code is k then `int p = Delta_r Delta_t sum c_k (rm weight(k)+rh weight(k+e0))`. Uniform remainder contribution at most `A e`; no sample rays used in this enclosure. Intersect polynomial integral with independently computed natural interval range. If candidate construction refuses or mixed classification remains, retain natural interval. Model export preserves exact fixed-point integer coefficients, remainder, domain and branch ranges, observation bounds. It does not replace the original history. All arithmetic bounds are exact rational or outward integer arithmetic, conditional on correctness of the analytic derivations and implementation; no independent formal audit.

### 4. Shared prefix and grazing-continuous correction

For hit-two, reflection is `d2=(2|L|²/R²-1)d1 + 2 sqrt(D)/R² (d1 cross L)`. Hence `delta=d2-d1=-2D/R² d1+2 sqrt(D)/R²(d1 cross L)`. It vanishes as D->0+ even when branch transfer jumps by 2/5. Compute the correction directly rather than subtracting unrelated interval directions. For each mixed cell or hit-two cell, integrate the first-prefix observable on the whole cell (polynomial if admitted), and add `hit_mass * range(delta_g)` with `delta_C=2/5+delta_y/8`, `delta_dy=delta_y`, `delta_dy²=delta_y(d1_y+d2_y)`, `delta_(2yC)=2y delta_C`. This is valid also for signed corrections (full interval multiplication). Intersect with initial enclosure. Additionally `int C = 3A/10 + (2/5)hit_mass + int dy/8` exactly. These corrections tighten existing leaf bounds without subdivision; no general caustic or branch derivative theorem. No assertion of continuity of full history or radiance at grazing.

### 5. Observer-driven refinement

The observation vector is `I_g=sum_cells int g`. A heap orders leaves by the width of their contribution to a chosen observation. Split the highest-width leaf into four dyadic children; update exact lower and upper totals by replacing the parent's endpoint contributions. Recount at checkpoints and check area conservation. Float ranking only chooses work, not acceptance or arithmetic bounds. All children retained. Different observer targets produce different adaptive partitions with the same leaf budget. This is a heuristic, not optimality or universal convergence theorem. Refinement evaluates new local geometry/models; querying the existing persistent representation does not. Fixed leaf budgets 256 and 1024; no automated tolerance/degree scheduler yet. Shared model caches were used for comparison runs, so timings are not cold performance comparisons. Fresh model cache for persistent sequence, with root bracket cache warm. Final 1024 leaves, 346 one-hit, 402 two-hit, 276 mixed; 748 terminal polynomial generators. Mixed region area 14255/2097152 (~0.679731%). 1364 total models including ancestors; stage increments 336/340/340/344 plus four original roots. Area-only adaptive 1024 width 2.6062399813e-5 vs uniform 5.1183335323e-4 (19.6388x); radiance-specific 2.2619367738e-4 vs 1.2379198794e-3 (5.47283x); dy²-specific 1.5489688785e-3 vs 8.3061099694e-3 (5.36235x); weighted radiance-specific 5.2107679159e-5 vs 3.8963772112e-4 (7.47755x). These are equal leaf counts, not equal runtime or universal speedup. Area-only refinement left dy² uncertainty 0.0730971 vs 0.0083061 for uniform (8.80x wider); refinement is purpose-dependent, not a universal improvement. Persistent final widths 9.0819346081e-5, 2.3795877803e-4, 1.6322214114e-3, 1.9034638864e-3, 5.2352345377e-5 respectively. Same final cells natural ranges vs full enhanced bounds improved radiance 114.22x, dy 133.05x, dy² 103.53x and weighted radiance 1346.87x. Relative to initial branch-aware polynomial without shared-prefix correction on these same final cells, improvements 1.06089x, 1.07095x, 1.01107x and 1.76671x, respectively. Natural comparison includes boundary mass atlas; not a comparison to another renderer.

### 6. KAN-inspired observer functions without new geometry

GitHub source `isopidi-stack/kan-model-ai`, tree `39db4f26c4a0d7eca5ebd10d9724e346675d28af`, core blob `9b8b2883ec8bce47bf84c46ec927ee8dfbfdf00e`. `TwistorKANLayer.evaluate_edge_functions` sums erf CDF and sinusoid/cosine edge bases; `MetacognitiveObserverLoop` computes image roughness feedback; `ProjectiveCP3MandelbrotEncoder` normalizes a homogeneous quadratic recurrence. The implementation's actual pi update is pi² (also in README), despite a conflicting docstring formula 2*omega*pi. No learned model or arbitrary feature compression imported; source inspection only. Inspiration: reusable local transformations, projective chart conditioning and observer-specific feedback. Our optical observer's error bounds are derived independently, not justified by neural model accuracy. `new_observe.py` reads only the serialized cells, terminal polynomials, interval ranges and hit masses. New scalar functions are dy^4, cos(2dy), and scaled erf `E(dy)=int_0^dy exp(-t²)dt`. For |dy|<=1, cosine degree-16 Taylor remainder <=2^18/18! (degree 17 with zero odd coefficient); E uses terms k=0..10 with alternating exponential-series remainder <=1/(11!*23). The polynomial kernel composes these with the stored generator using Horner and adds the analytic scalar remainder. Cos is decreasing with |dy| on [0,1] (2<pi); E monotone. Mixed regions use range and hit-mass mixture bounds. Bounds from the archived 1024-cell model: fourth [0.11474276997674193,0.11744952157942577], cos [0.5418259170999501,0.5463680723505229], E [-0.001599969130501711,0.0004928748205664131]. Printed endpoints rounded for display, exact fractions in JSON. New geometry calls zero by code path, not instrumented hardware telemetry. Reference values 0.11584260072616578, 0.5441972752199543, -0.0005910189752476442. 285/285 global and selected-cell numerical comparisons pass. Also five lambda reweight comparisons from stored linear observations pass. No claim arbitrary nonlinear observables can meet arbitrary accuracy without refinement.

### 7. Validation and preservation

`validate.py`: 80 global comparisons across 16 experiment snapshots; 6144 leaf comparisons (five original observations plus fourth moment) at 16/32 quadrature order: 5742 strict numerical inclusions, 402 roundoff discrepancies only in exact full-hit mass, max discrepancy 4.4181e-19. Independent exact rational cell mass check for all 748 classified leaves reconciles these; do not count these 402 as strict numerical inclusion. 10632 polynomial component comparisons: 2740 exact rational x-direction of the first reflection, 7892 85-decimal-digit separate Cartesian comparisons, all pass. 1496 classified point labels agree. Partition is verified recursively and total area one. Reference global quadrature at 32/64/128 Gauss nodes with grazing substitution, max last change 1.82e-15, not certified integral proof. Local quadrature max 16/32 change 3.21e-9, because clipped boundary graphs can change integration cases within the t slab. Global reference: hit mass .025032454774608845, C .309937742856514, dy -.0006019124266251876, dy² .2639598736566134, weighted color .03675599637883324. Initial validator output serialization failed on numpy.int64; raw partial JSON and log retained. Next validation exposed 2579 apparent mismatches because the exact rational first x component had zero error and was compared against a rounded 85-digit reference. Final version tests that component by exact rational arithmetic and keeps all original failed comparisons and source. No kernel fix or relaxed tolerance used for this issue. The 402 mass discrepancies are separately labeled reference roundoff and exact-mass reconciled. Numerical references do not establish formal enclosure; proof structure is in sections above. `adaptive_histories.png` plots actual persisted cells and an independently sampled numerical contour (not certified pixel locations), plus measured ratios.

### 8. Limits and next step

This is an initial working branching observer, restricted to parallel launch, two disjoint spheres and two-hit cap, a known star-shaped domain in a four-wedge atlas, scalar readouts and bounded polynomial approximations. General camera pose, arbitrary non-star-shaped nonlinear histories, global chart transitions, multiple reflected branches, differentiating the full piecewise observation, and efficient native implementation remain open. No performance superiority claim. No GitHub publication or integration. A particularly promising next step: use the analytic grazing correction and exact moving-boundary flux to differentiate the observation, including jump terms; develop a cost-aware observer scheduler that chooses between chart refinement, polynomial degree, arithmetic precision and exact symmetry identities. Do not discard geometry when an observation happens to be insensitive to it.

Reproduce in a scratch copy: `python -B observer.py` (initial comparison; move its RESULTS.json/PERSISTENT_GENERATOR.json to INITIAL_* if retaining), `python -B enhanced.py`, `python -B validate.py`, `python -B new_observe.py`, `python -B validate_new.py`, `python -B plot.py`. Python standard library for arithmetic and observers; NumPy, SciPy, mpmath and matplotlib for references/plot. Timing local and non-certifying. `UPSTREAM.json` records preserved source identities. All source/outputs are local to this research drop.


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_9(1).zip
SHA256: `dfe97a86ab04a9b241e1419fe6ea9014e96b19a2f4e0ebee3f0e807fda06f246`
Manifest entries: 15


### Member inventory

- ORTHOGONAL_RESULTS.json (6010 bytes)
- RESULTS.json (236265 bytes)
- SPECIFICATION.md (10495 bytes)
- UPSTREAM.json (455 bytes)
- VALIDATION.json (9906 bytes)
- boundary_upstream.py (3267 bytes)
- interval_upstream.py (4484 bytes)
- orthogonal.log (6011 bytes)
- orthogonal.py (1908 bytes)
- plot.py (1960 bytes)
- run.log (2742 bytes)
- spectral.py (4699 bytes)
- spectral_boundary.png (175724 bytes)
- validate.py (5339 bytes)
- validation.log (1963 bytes)
- SHA256SUMS.txt (1222 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra (PAOHA) v0.9
## Spectral boundary observer — exploratory, non-certifying research

Named in honor of Sir Roger Penrose and Gemini–Argon. This increment uses standard cosine expansions and validated boundary quadrature; it is inspired by projective and harmonic ideas, not a claimed new Penrose transform, physical standing-wave solver, or new physical law. The older Gemini conversation was not available or inspected.

### 1. Question and restricted optical scene
Can standing-wave representations help extract finite-pixel information from mixed optical histories without resolving every ray? Distinguish (i) coverage, (ii) a reusable spectral representation, (iii) a certified observation residual. Retain original ordered histories and domain, not merely spectrum. This is a continuation of v0.4 and v0.8; UPSTREAM.json records authenticated archive hashes and manifest counts. Copied sources are byte-identical to the v0.4 loose source files. No project imports or production changes.

First sphere center (5/2,0,0), radius 1; second center (-5/2,1/10,0), radius 4/5. Parallel launch from physical x=0 in direction +x. Pixel launch transverse coordinates y=.09+.03u, z=-.015+.03t, (u,t) in [0,1]^2. Physical area scale .0009; all reported coverage/moments normalized to this pixel. First reflection always occurs, second reflection is the binary observable; stop after second event (not an infinite escaped-history radiance model). Tangency has measure zero and is excluded from second reflection. Constant branch radiances would integrate as C1+(C2-C1)M00; general varying radiance needs weighted moments, not the indicator moments alone.

With q=y²+z², s=sqrt(1-q), the first intersection is (5/2-s,y,z), d=(2q-1,2sy,2sz). The impact vector for sphere 2 is L=(-2sez,-(10s-1)z,(10s-1)y+e(2q-1)). D=R²-|L|². Exact interval certificates on the entire pixel: D_u strictly negative (upper approximately -.37284338), D(0,t)>0, D(1,t)<0, second sphere forward dot product >3.88, origin-to-second-sphere squared distance minus R² >15.39. Hence the two-reflection domain is exactly u<g(t) with a unique smooth graph g. No global star-shaped hypothesis needed locally; this one graph is NOT general chart coverage. First reflector is in forward half-space and second wholly behind the launch plane before that reflection. The unit normal and direction formulas guarantee outgoing first event. No competing third reflector.

### 2. Spectral representation and bounds
Let f=1_{u<g(t)}. phi_mn=cos(m*pi*u)cos(n*pi*t), M_mn=integral f phi_mn du dt. The orthogonal projection coefficients are b_mn=(2-delta_m0)(2-delta_n0) M_mn. Only M00 contributes to uniform full-pixel average; the nonzero modes integrate to zero. The zero mode cannot be inferred simply by canceling the others (the constant fields 0 and 1 share all nonzero moments). The coefficient calculation is
M_mn=integral_0^1 G_m(g(t)) cos(n*pi*t) dt,
G_0(r)=r, G_m(r)=sin(m*pi*r)/(m*pi) for m>0.

Graph derivative g'=-D_t/D_u. Certified midpoint bracket by 65 dyadic sign steps. On each panel, a derivative bound on the whole pixel strip encloses the graph around its midpoint value; tighten g' using that enclosure. The scalar integrand derivative is cos(m*pi*g)g'cos(n*pi*t)-n*pi G_m(g)sin(n*pi*t). For interval derivative [L,U] on a panel of length h, paired midpoint deviations give integral = h F(midpoint) + error with |error| <= (U-L)h²/8: for paired ±s, difference from twice midpoint lies between ±(U-L)s; integrate s from 0 to h/2. Natural outward interval operations preserve these bounds. 192 fractional bits. Pi via Machin identity with alternating arctan remainder; trigonometric interval enclosure via exact periodic reduction, midpoint Taylor polynomial with derivative bound 1 and Lagrange remainder, then unit Lipschitz bound for variation. No use of float to choose range-reduction integer or certify a predicate. Floats in report are approximate displays; exact rational endpoints are authoritative.

### 3. Experiments
Order K=4 in each coordinate, 25 moments. 16,64,256 boundary panels; M00 widths 3.4083979266762577e-4, 2.1286356946587816e-5, 1.3301302399357043e-6. Maximum moment widths .0424891983240041,.0030043195973780963,.00019750651830855427. The 256 panel M00 interval approximately [0.3305689588996062,0.33057028902984614]. Independent 80-decimal Cartesian discriminant, root isolation and 32/64-point Gauss–Legendre reference M00=.33056940724370196611..., maximum moment difference 1.06846e-52; reference quadrature is not certified. All 75 global moment inclusion comparisons, 336 graph midpoint inclusion comparisons, 6 new sensor comparisons, 100 thin strip comparisons, 768 trig endpoint/center checks passed (1285). Additional eight orthogonal observer checks passed (3 integrated +5 Bessel coefficients). Not an independent human audit; no claim of complete validation.

Rectangular interval classification depth 11: 9109 nodes, M00 width .0005407333374023438, .66939 seconds; 256 spectral panels 3.97449 s, width 406.53 times tighter. Direct DC-only same graph and same 256 panels yields bit-identical interval endpoints, 1.36875 s in separate cold process (additional warm measurement in validation). Local Python timings, no equal-runtime optimization, no speedup from harmonic basis for uniform pixel average. The tighter DC bound comes from the boundary graph. 4 synthetic thin strips at x=1/3 with widths 2^-20,-40,-80,-120; all 1024 horizontal midpoint samples miss, exact DC and all 25 moments bounded. Tiny DC is exactly 2^-120, first cosine moment positive approx half of that with width 5.2572e-57. These strips are analytical adversarial fixtures, not demonstrated physical reflected domains. Thin-feature detection requires domain knowledge, not a generic guarantee from Fourier samples.

Straight edge f=1_{u<1/3}: analytic cosine coefficients M_m0=sin(m*pi/3)/(m*pi) (m>0), M00=1/3. Numeric reconstructions at orders 4,16,64 retain Gibbs overshoot (order64 max 1.0866086, min -.0923098 on 20001 points). L2 residual falls, but projection is not a physical coverage map and must not be clamped silently. For actual curved binary domain, Parseval gives ||f-P_K f||²=M00-sum_{mn}(2-delta_m0)(2-delta_n0)M_mn². With 256 panels, L2 residual approx [.15148263,.15152736]; substantial unresolved spectral detail, even with tight DC.

### 4. Observer algebra and genuine cancellation
For finite-band weight w=sum w_mn phi_mn, observation integral f w =sum w_mn M_mn, with interval arithmetic for uncertainty. Use saved moments only. Tested w=1+.4 cos(pi u)-.2 cos(2 pi t)+.1 cos(pi u)cos(pi t), nonnegative by triangle bound. Reference .4419046151877..., interval approximately [.4418981883691531,.4419114896356272]. Analytic positive sensor w=exp((cos(pi u)+cos(pi t))/4). First use product of degree-four exponential Taylor polynomials, expand powers of cos into finite harmonic sums via binomial identity, bound product remainder using e^(1/4)<2 and scalar error <=2*(1/4)^5/5!; total width 5.02236e-5. This is a weighted pixel response, not conventional uniform DC.

A better observer uses orthogonal projection Q onto the same 25 modes. For f,w in L2, exact identity
< f,w > = < Qf,Qw > + < (I-Q)f,(I-Q)w >,
so |tail| <= ||(I-Q)f||_2 ||(I-Q)w||_2. Cross terms vanish, not merely individual harmonics' uniform integrals. For w as above, e^(a cos theta)=I_0(a)+2 sum_{n>=1} I_n(a) cos(n theta), where I_n(a)=sum_{k>=0}(a/2)^(2k+n)/(k!(k+n)!). This follows by expanding exp((a/2)e^(i theta))exp((a/2)e^(-i theta)) and grouping exponents, absolutely convergent. Bound each nonnegative series by partial sum 24 terms plus first omitted term divided by 1 minus the subsequent ratio upper bound. Product projection coefficients are A_i A_j. Full sensor squared norm I_0(2a)^2, projected squared norm (sum A_i²/(2-delta_i0))². Hence sensor L2 residual bounded near 5.2600408718973e-7. Multiply by certified indicator residual upper to bound missing contribution 7.970401098439e-8. Integrate retained coefficients via saved M_mn. Total width 7.340366707418253e-6 (6.8421 times tighter than original Taylor remainder method, same moments and no additional geometric evaluations). Interval approx [.41321348433335503,.41322082470006244], independent reference .41321686726171013... . Residual bound distinct from total interval width; retained coefficient uncertainty dominates. This is mathematical wave-mode cancellation for a smooth weighted observer. It does not remove discontinuities or produce physical interference. A sharp sensor with substantial unresolved harmonics may not benefit. Uniform sensor has exactly zero spectral tail but its DC must be known.

### 5. Consequence and next step
Use geometry for the zero mode, bounded spectra for repeated smooth observations, and retain exact history for refinement. A hybrid observer may choose whether to pay for spectral modes based on anticipated queries. Next test multiple charts, adjacent pixels, adaptive mode sets, weighted optical radiance and pixel filter functions; compare total time against boundary-only and polynomial integration with equal error targets, not merely equal cell counts. Physical coherent waves require optical phase/path length, wavelength, polarization and a physical propagation/interference model; none was implemented here. This experiment uses flat pixel cosine modes, not spherical CP1 Casimir harmonics or a physical electromagnetic standing wave. Direct boundary integration remains preferable for a single ordinary coverage observation in this benchmark. No claims of general scene superiority, arbitrary topology, full image reconstruction, GPU performance or independent audit. Local archive only; all formal production/certification locks unchanged.

### 6. Reproduction and custody
Run `python spectral.py`, `python validate.py`, `python orthogonal.py`, `python plot.py` in this directory. Python standard library for core arithmetic; mpmath, numpy, scipy and matplotlib for references/plot. Cold DC timing separately with `python -c 'import spectral as S; print(S.run(256,0))'`. Raw results, logs, upstream identities, full implementation, and visualization included. Plot is a numerical visualization of reference values, not a certified reconstruction. The discarded initial launch command was rejected by the tool before creating files; no numerical run from that invocation. No changes to prior archives, GitHub, or production code. 


---

## Archive Penrose_Argon_Optical_History_Algebra_v0_10(1).zip
SHA256: `002ce9c349d853876686545817634ebfd77455d1249ba4b983f11ec65ea9409c`
Manifest entries: 24


### Member inventory

- EDGE_INITIAL_RESULTS.json (58202 bytes)
- EDGE_RESULTS.json (70368 bytes)
- GRAZING_RESULTS.json (6565 bytes)
- QUOTIENT_RESULTS.json (2744 bytes)
- SPECIFICATION.md (15131 bytes)
- SPHERICAL_RESULTS.json (1832 bytes)
- UPSTREAM.json (755 bytes)
- V09_SAVED_CERTIFICATES.json (236265 bytes)
- VALIDATION.json (1114 bytes)
- boundary_upstream.py (3267 bytes)
- edge.log (2675 bytes)
- edge_initial.log (2615 bytes)
- edge_initial.py.txt (4578 bytes)
- edge_quotient.py (5590 bytes)
- grazing.log (400 bytes)
- grazing.py (1209 bytes)
- interval_upstream.py (4484 bytes)
- quotient.log (2745 bytes)
- quotient.py (6127 bytes)
- spectral.py (4699 bytes)
- spherical.log (1833 bytes)
- spherical.py (2864 bytes)
- validate.py (3309 bytes)
- validation.log (1115 bytes)
- SHA256SUMS.txt (1988 bytes)

### Verbatim specification

# Penrose–Argon Optical History Algebra (PAOHA) v0.10
## Observational quotient algebra, harmonic transport and bounded grazing cancellation

Exploratory research named in honor of Sir Roger Penrose and Gemini–Argon. This is a new computational synthesis of standard linear algebra, harmonic analysis, geometric optics and validated integration; it is not a Penrose transform, gauge-field solution, or claim of novel foundational physics. The original optical history (T, Omega, C, J), ordered provenance and measure remain the source of truth. Do not replace them by a lossy quotient unless the specified use has been proved safe.

### 1. Exact observational equivalence and future closure

Let F be a real or complex Hilbert space of fields (or a finite-dimensional distribution space with the usual pairing), U bounded linear transport on F, and O_g(f)=<g,f> with convention linear in f. Fixed-geometry pushforward of a measure is linear; weighted transport and loss remain linear when the weights do not depend on the distribution. A nonlinear ray map can induce a linear operator on distributions. A fixed emission term makes the map affine; differences still obey its linear part, but absolute observations must retain the affine offset. State-dependent geometry, nonlinear observers and a general coherent optical model are not covered automatically.

For a family G of sensor rows and a monoid P of allowed transport words containing identity, let V=closed span{U_p^*g : p in P, g in G}; N=V^perp. Then f~h iff f-h in N iff all those future observations agree. N is closed and invariant under every allowed U: <U_p^*g, U_a n>=< (U_p U_a)^*g,n>=0. Conversely any invariant subspace N' annihilated by G lies in N by iteration. Hence N is the largest transport-stable invisible linear subspace. V is the smallest closed adjoint-invariant observer space containing G. The induced map [f]->[Uf] is well-defined on F/N. The finite-dimensional dimension claim is for the linear quotient on the full vector space; a probability normalization constraint may make one coordinate redundant. No minimal nonlinear encoding or universal compression is claimed. For infinite-dimensional distributions, use an appropriate dual pairing and annihilator; the Hilbert statement does not automatically apply to singular delta measures in L2. If allowable continuations are state/path-dependent, represent their domains and include the relevant gated pullbacks, or use a history-indexed family; do not assume an unrestricted monoid is the physical continuation set.

`quotient.py` closes rows using exact rational Gaussian elimination. Fixture: 16 equally spaced direction labels on a plane, two fixed planar mirror reflections i->-i and i->3-i modulo 16, and ideal angular gates. A direction label represents angle i*pi/8. Gates are diagonal transmission operators, not a model of finite spatial mirror apertures. Starting with total mass, lossless reflection closure rank 1, periodic gate rank 4, and gate transmitting five consecutive labels rank 16. A five-direction sensor with lossless reflections also generates rank 16. For rank-deficient cases use exact nullspace vectors to construct 27 different nonnegative normalized distribution pairs, compare 864 randomly chosen future words, and check exact closure. Full-rank cases have no nullspace pair to test. A simple mass-indistinguishable pair (unit impulses at 0 and 6) gives transmitted masses 1 versus 0 after the five-bin gate. 4 rank and 94 closure assertions. These are exact finite linear-model results, not a spatial ray-tracing benchmark.

### 2. Coordinate gauge versus observer equivalence

For spinor (a,b) nonzero, direction d=(2 Re(conj(a)b),2 Im(conj(a)b),|a|^2-|b|^2)/(|a|^2+|b|^2) is invariant under common nonzero complex rescaling. Along an oriented line, b_perp=p-(p dot d)d is invariant under p->p+t d. This is an oriented-line representation gauge, not permission to erase a physical launch endpoint or optical phase. 256 exact Gaussian-integer spinor rescaling comparisons and 256 along-line comparisons. Neither is merely invisibility to one selected detector.

For a rectangle Q with Neumann boundary, the uniform observer kills every nonconstant cosine eigenmode. For any zero-mean h in L2(Q), its cosine expansion defines the zero-mean weak Neumann potential u with Delta u=h by dividing nonconstant coefficients by -lambda_mn. Parseval and the positive first nonzero eigenvalue yield a well-defined weak solution (indeed H2 on a rectangle); the zero mode remains free for u. Thus this observer's invisible subspace is the range of the Neumann Laplacian on its L2 operator domain. It is not in general a physical gauge redundancy: other sensors distinguish h, and f+h need not be a valid nonnegative optical field. Exact discrete counterpart: connected 4x4 grid graph Laplacian (positive sign convention), rank 15, 128 exact reconstructed zero-sum perturbations and 128 scaled pairs inside [0,1] with the same mean. Flux telescopes. These are exact linear observations, not a proof of cohomological equivalence with Penrose's transform.

### 3. Spherical harmonic closure and its failure

The degree-l spherical harmonics are restrictions of homogeneous harmonic polynomials of degree l in R3. For orthogonal R, the chain rule gives Delta(H(Rx))=(Delta H)(Rx); degree and spherical measure are preserved. Fixed plane reflection R=I-2nn^T/(n^T n) therefore preserves each degree and its L2 inner product. A finite union of whole harmonic degrees is an exact future-observer subspace for direction-only lossless planar reflections; constant scalar attenuation also preserves it. This does not imply that positions, finite apertures, nearest-hit changes or curved mirrors preserve the same space. The direction sphere is CP1 via the usual spinor representation; no physical standing electromagnetic waves have been implemented.

`spherical.py` constructs harmonic bases exactly via the polynomial Laplacian kernel for degrees 0..4 (25 total dimensions), five rational reflection matrices, 25 exact blocks, exact Gram isometries and involutions, five exact two-reflection ordered compositions. Gram integrals are normalized spherical monomial moments: zero for odd exponents and product (a_i-1)!!/(sum a_i+1)!! for even exponents. All 77 assertions pass. A passive ideal angular gate a=(1+z)/2 generates a^n after n repeated gates; its overlap with P_n(z) under normalized spherical measure is (n!)^2/(2n+1)!>0, verified n=1..12. Degrees strictly grow, so the future mass observer space is infinite-dimensional if arbitrary repetitions are permitted. This is not a claim that a single physical finite mirror scene permits these repetitions.

### 4. Exact nonlinear information recovery

Parallel launch +x, sphere radius 1 centered ahead on x-axis, transverse coordinate y=u/2, u in [-1,1], z=0. Reflected d_x=2y^2-1=u^2/2-1. Let two launch densities on [-1,1] be f_±=(1±P_{2k}(u))/2. The Legendre bound |P_n|<=1 guarantees nonnegative normalized densities. All input monomial moments through degree 2k-1 coincide by orthogonality. However outgoing d_x^k moments differ by integral P_{2k}(u)*(u^2/2-1)^k du = 2^(k+1)*((2k)!)^2/(4k+1)!>0. This follows by extracting the highest-degree term and using Rodrigues' formula / integration by parts. Exact symbolic verification k=1..8: 72 invisible input moment equalities and 8 nonzero outgoing differences. Arbitrarily many finite input moments can therefore be insufficient for a later nonlinear observation of sufficiently high order. For example k=2 gives 4/315. This is a classical optical counterexample, not physical interaction among independent rays. `quotient.py` has 1812 counted assertions inclusive of these, finite closure, gauge and Neumann fixtures.

### 5. Localized observer quotient for the v0.9 curved pixel

Byte-identical v0.9 `RESULTS.json` copied as `V09_SAVED_CERTIFICATES.json` and the three interval/geometry sources copied. Upstream archive, all 15 manifest entries, all 16 members and standalone parity independently rehashed by the authoring process; see UPSTREAM.json. The prior mathematical certificate establishes a single physical two-reflection domain u<r(t) on [0,1]^2; branch grazings have measure zero. Scene: parallel +x launch, first sphere (2.5,0,0) radius1, second (-2.5,.1,0) radius .8; y=.09+.03u, z=-.015+.03t. Saved per-panel graph ranges [l_i,h_i] and global cosine moments M_0j j=0..4. No new geometry evaluations during the new sensor-query routines. Correctness conditional on the saved graph/moment certificates and arithmetic; no new independent formal audit of those premises.

Define f=indicator(u<r(t)), f0=indicator(u<l_i) on panel i, U_i=[l_i,h_i] x [a_i,b_i]. Then q=f-f0 is supported on U=union U_i and 0<=q<=1. For any test p=sum a_j cos(j*pi*t), exactly

  O_g(f)=O_g(f0)+sum a_j (M_0j(f)-M_0j(f0))+integral_U q(g-p).

If residual g-p belongs to [L_i,H_i] on U_i, integral over U_i lies in [min(0,L_i)*area(U_i), max(0,H_i)*area(U_i)]. This bound holds for every admissible field, not only the nominal reference graph. Baseline polynomial integrals are exact rational, cosine baseline integrals and residuals use inherited 192-bit outward rounding and validated trig. Residual DC constrained additionally to [0,area(U)]. Compared direct strip range (p=0), best tested DC constant, and adaptive Fourier anchor, intersecting independent valid bounds. Float least squares and scipy HiGHS LP propose coefficients, rounded to rational with denominator 10^6 before exact certificate evaluation. Float optimization is not trusted for proof or a claim of optimality. LP objective models the interval width using signed coefficient splitting and per-strip positive/negative residual bounds; rounding, interval intersection and dependencies mean this is a heuristic proposal, not a certified optimum. First candidate-only experiment saved in EDGE_INITIAL_RESULTS.json and edge_initial.py.txt; its source referenced the adjacent prior directory. Final script is standalone given the local copied certificate. Full unshrunk spectral fit sometimes worsens bounds; retain that result, not just favorable cases.

Six sensors: u, u^2, t, u+t/2+ut/4, (u-1/3)^2, and indicator(t<1/2). The sharp half sensor is aligned to all tested panel endpoints; no general sharp sensor alignment claim. Panels 16,64,256. At 256, unresolved area .0003797194347. Widths (direct vs final): u 1.22967109e-4 vs 2.73594096e-6 (44.945x); u^2 3.98772592e-5 vs 1.60284424e-6 (24.879x); t 1.90601357e-4 vs 1.81931996e-5 (10.477x); mixed 2.33698719e-4 vs 1.18969863e-5 (19.644x); notch 9.58350756e-8 vs 7.43612589e-8 (1.289x); sharp 1.89859717e-4 vs 3.59446884e-5 (5.282x). For t the improvement beyond the DC anchor alone is 7.021x. Notch has little remaining benefit because it is already small on U. Unshrunk full harmonic fit for notch is worse than direct by ~9.7% at 256 panels. All new sensor reference integrals in all six reported methods passed 108 comparisons. No speedup factor claimed: compared same saved representation, not equal runtime against new direct boundary quadrature. This is post-construction reuse, not free construction of all moments. For uniform brightness use the saved DC directly.

### 6. Stronger optical cancellation at grazing

The exact squared difference between incoming and outgoing unit directions at second specular reflection is ||d2-d1||^2=4(n dot d1)^2=4D/R^2, where D is the second sphere unit-direction quadratic discriminant R^2-|L|^2. Near the boundary D=0 the two directional branches coincide even though their history labels and potentially their radiance/transfer differ. In this scene D_u<0 and |D_u|<=L from the saved global certificate. For u<r(t) in U_i, D(u,t)<=L(r(t)-u). Let w_i=h_i-l_i and dt_i=b_i-a_i. If we keep the exact first-history direction on U_i and omit the second-reflection correction there, the integrated norm of the omitted change is bounded by

  B1=sum_i 4 sqrt(L)/(3R) * w_i^(3/2)*dt_i.

The integrated squared change is bounded by B2=sum_i 2L/R^2*w_i^2*dt_i. Derivation: integrate 2 sqrt(L(r-u))/R and 4L(r-u)/R^2 over u from l to r; replace r-l by w. Bounds are for the omitted boundary correction only, not the error of the complete pixel calculation. Any K-Lipschitz direction sensor with equal branch optical weight has omitted observation error <=K B1; squared-change is its own diagnostic, not a universal squared-error-to-brightness conversion. With unequal throughput, discontinuous material contrast, optical path phase, further reflections or nonlinear sensor response without a Lipschitz bound, these conclusions cannot simply be applied. Generic unit-direction bounds 2 area(U) and 4 area(U), respectively.

`grazing.py` calculates upper bound constants using only saved certificates, no new rays. At 256 panels, generic 7.594388694e-4 vs B1<=1.007966323e-5, reduction 75.344x; generic squared 1.518877739e-3 vs B2<=3.135503112e-7, reduction 4844.128x. At panels 16,64,256 the B1 ratios are 18.281,37.447,75.344 and B2 ratios 285.755,1196.805,4844.128. At fixed geometric uncertainty, a tolerance 2e-5 can admit omission of the directional boundary correction while an arbitrary unit material jump (area bound .0003797194) cannot. This is an observation-specific collapse of an uncertainty contribution, not a decision that every ray in the boundary strip is resolved. Further propagation may reveal differences; use the future-observer condition or retain a conservative residual and original history.

### 7. Validation and reproduction

`validate.py` is a separate 85-decimal-digit Cartesian quadratic-discriminant and reflection implementation. Gauss–Legendre integration at 32/64 nodes per half for six sensor references; observed max delta ~1e-86 (not a certified integral or exhaustive proof). 108 sensor comparisons, 672 boundary-root inclusions, 2016 pointwise grazing discriminant bounds and 2016 Cartesian identity checks = 4812. Max identity rounding residual ~1.78e-85. These are sampled reference checks, not the source of the analytic enclosure. Together with 1812 exact quotient and 77 exact spherical checks, total 6701 counted checks (some assertions cover multiple equalities; no statistical independence assumed).

Run in this directory: `python quotient.py`, `python spherical.py`, `python edge_quotient.py`, `python grazing.py`, `python validate.py`. Dependencies Python, sympy, numpy, scipy, mpmath. Saved v0.9 certificate allows independent execution of these scripts without re-running its geometry. All local exploratory only; no production code, GitHub, formal Gate 9J.1, dependency preflight, downstream or certification changes. No independent human audit or performance superiority claimed. Proposed next: combine stable harmonic blocks, adjoint/gated future observability, spatial boundary atlas and exact/interval geometry in a multi-reflector scene. Treat diffraction/coherent interference as a separate physical extension. Maintain conservative bounds for unavailable future observations rather than claim that observer-relative equivalence is a true physical gauge.
