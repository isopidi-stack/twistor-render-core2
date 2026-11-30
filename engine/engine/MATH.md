# Governing mathematics

The exact reference uses reduced rational numbers (BigInt numerator, positive BigInt denominator), exact complex pairs and arbitrary-size integer arithmetic. Exact means exact relative to represented inputs, not exact knowledge of physical reality.

## A. Penrose incidence and gauge

Use c=1, H(x)=[[z,x-iy],[x+iy,-z]], X=H(x)-tI, Z=(omega,pi), omega=iX pi. J=[[0,I],[I,0]]. Z is a nonzero homogeneous CP^3 representative. Real physical null rays satisfy Z^H J Z=0. An event is the totally null rank-two plane L_X=[iX;I] in Gr(2,4); recover X=-i Omega Pi^-1 where the lower block is invertible. General planes use one of six row-pair charts L (L_P)^-1; the Pluecker coordinates are the six minors. Finite-chart singularity is not rank loss. A single null ray is not a selected spacetime event. Physical phase/frequency and optical start/stop are supplementary state, not projective gauge.

For spinor (a,b), N=|a|^2+|b|^2, direction d=(2Re(conj(a)b),2Im(conj(a)b),|a|^2-|b|^2)/N. ||d||=1 and H(d)pi=pi. Therefore X(t+s,x+s d)pi=X(t,x)pi. Historical connected V1 uses H+tI: convert time coordinate explicitly (and verify physical direction convention) before integrating. Do not silently overwrite historical sources.

M(deltaX)=[[I,i deltaX],[0,I]], deltaX Hermitian; M^H J M=J, inverse negates deltaX. Lower and upper anti-Hermitian off-diagonal shears are exact SU(2,2) generators. Arbitrary chains are kept in factor order; numerical dense flattening is not an authoritative recovery method.

## B. Observer and material state

Recorded quaternion q=(x,y,z,w), n=sum q_i^2>0; A=[[w-iz,-y-ix],[y-ix,w+iz]]. A^H A=nI. B=H(b) for rigid spatial translation. Homogeneous M=[[A,iBA],[0,A]], N=[[A^H,-iA^H B],[0,A^H]]. NM=nI, M^H J M=nJ; M/sqrt(n) in SU(2,2). X_world=A X_camera A^H/n+B. Do not multiply the lower A block by n: this introduces a dilation and is not the recorded rigid motion. Normalize algebraically, no rounded square root required. Active SL(2,C) map X'=A X A^H, pi'=(A^H)^-1 pi; physical Doppler D=||pi'||^2/||pi||^2 requires physically normalized photon data. Spectral radiance D^3 and bolometric D^4 are historical restricted physical-model results, not general conformal radiance implemented here.

Relational frame: h(Z,S)=Z^H J S; choose four independent S_i and Y with h(Y,S_i) nonzero. C_i=(J S_i)^T/h(Y,S_i); r=C conj(Z); Z=conj(C^-1 r). Let B=C^-1, transformed Hermitian Q_r=B^H Q^T B. Frame transition r_b=C_b C_a^-1 r_a. Independent homogeneous rescaling of source twistors cancels. The bounded cross-ratio F=A/(A+B), A=|h(Z,S)h(Y,T)|^2, B=|h(Z,T)h(Y,S)|^2 is projective and simultaneous SU(2,2) invariant when A+B>0. Common-zero is unresolved. Positive-norm normalization of indefinite pairings is not generally invariant.

Degree-d Veronese monomials r^alpha, |alpha|=d, yield CP^(binom(d+3,3)-1); recover [r] using r_k^(d-1)r_j at a nonzero pure pivot. Verify image membership by projectively comparing the reconstructed lift. No new physical degrees of freedom. Higher-degree observer identities and Sym^d covariance historical in M20; current core evaluates/reconstructs degree 1..10, not general symbolic symmetric-power matrices.

## C. Temporal and spatial information

A scene is a state plus explicit evolution generators, not independent frames. Two actual measurements at different times are different spacetime events even for a stationary object. A shared world anchor is a reference on a chosen spatial slice, not proof of identical physical point. Finite linear observer duality: f_{j+1}=U_j f_j, g_j=U_j^H g_{j+1}; g_j^H f_j invariant. Future observer closure V=span of all words of permitted adjoint generators on selected observer vectors; N=V^perp. Finite-dimensional closure implementation iterates until basis stabilizes. Only under the specified permitted transports is quotient stable. Never call observer-specific invisibility a physical gauge without a proof. Backward adjoint is not dissipative transport inverse.

For organized detector data, zero-extended backward differences on u,v,t commute; inverse is corresponding prefix sums, including boundaries. Select operators independently for geometry and color; a full mixed derivative is not always a smaller payload.

## D. Ray-depth factorization

For OpenGL camera axes and axial depth s=-z_c, d=( (u-cx)/fx, -(v-cy)/fy, -1 ). This direction is not normalized, by design. Given exact world numerator P=D x_world, rational R,b,K, define k=round(-D [R^T(P/D-b)]_z), P_hat=round(D b+k R d), rho=P-P_hat. Recovery P=P_hat+rho. Nearest-even rounding is exact. Ternary coverage of the real shoe Step 5 is empirical for that export; arbitrary inputs may need escapes. The encoded depth does not assert the measured point lies precisely on an ideal ray. Preserve timestamps, RGB, pixel identity and calibration separately. Capture API preserves specified integer fields, not arbitrary OBJ/PLY bytes or unsupported attributes.

Visibility: world-to-camera pullback and projective detector coordinates, compare predicted depth with measured interval plus declared tolerance. An occlusion candidate is behind a nearer measured surface. A compatible depth is not verified physical point identity. Detector-edge, confidence, physical error bounds and strict reciprocal mapping remain external evidence. Grouping requires pairwise admitted reciprocal edges supplied by caller, one point per view, exact squared Euclidean distance <= limit^2. Deterministic greedy cliques need not be globally optimal; retain ungrouped observations. Never merge via unchecked transitive chains.

## E. Multiscale local frames

Hierarchical 32/8/2 mm addresses (D=100000), exact integer floor division with a common origin. Addresses are not approximating voxels. Fit an orientation externally, then choose any nonzero integer quaternion q; its rotation R is exactly orthogonal. For P,A integer, Q=round(R^T(P-A)), rho=P-A-round(RQ). Since e=Q-R^T(P-A) has ||e||<=sqrt(3)/2 and orthogonality preserves it, |rho_i|<=sqrt(3)/2+1/2<2. rho_i integer implies {-1,0,+1}. Decoder reconstructs A+round(RQ)+rho exactly. The exact rational orientation may differ slightly from an SVD estimate; store the actual q. Height h(u,v) is not necessarily single valued in arbitrary patches. Preserve all local coordinates and residuals. Shared-world observation residuals are distinct from local-frame rounding residuals and must both be stored.

Fixed reference-frame transitions telescope around loops. Genuine surface holonomy needs a separate geometric connection. For a smooth orientable surface and appropriate contractible loop, Levi-Civita holonomy equals integral Gaussian curvature modulo 2pi, up to orientation. Not yet implemented on measured geometry.

## F. Continuous optical observer

Static, finite, non-scattering Gaussian material model. alpha_i(s)=w_i exp(-1/2(o+s d-c_i)^T Q_i(o+s d-c_i)); exact rational unit spinor direction, Q_i=iv I+(lv-iv) a a^T, iv=1/width^2, lv=1/length^2. Require positive-definiteness bound, nonnegative absorption weights/source colors and finite positive length. No moving-medium light-cone dynamics. Complete the square A=d^TQd, B=d^TQ(o-c), p=-B/A, C=(o-c+pd)^TQ(o-c+pd). Depth tau_i= w exp(-C/2) sqrt(pi/(2A)) [erf(sqrt(A/2)(s-p))] between endpoints. Evaluate via outward integer intervals (grid 2^-192, Machin pi, integer sqrt, alternating exp/erf with remainder, asymptotic erfc tail bound). Tiny positive terms get upper bounds, not silent zeros.

Let optical-depth coordinate x, total tau and group depth a. A group fraction f in [0,1] with integral a has weighted mass E_group=integral exp(-x)f dx in [exp(-(tau-a))(1-exp(-a)),1-exp(-a)]. Rearrangement proof: weight decreases, extrema put all mass first/last. Combine groups by independent and centered color expressions and intersect with overall color range. For one constant color S, E=S(1-T), T=exp(-tau). This bounds continuous mixture error separately from roundoff; does not equate approximate mixed-source emission to exact emission.

Ordered operators (Tf,Ef) o (Tb,Eb)=(Tf Tb, Ef+Tf Eb), interval arithmetic with outward rounding. Retain each cell and its component depths. Refinement of an identical represented expression may intersect independently computed valid intervals, never destroy old evidence. Current 192-bit grid is fixed, not arbitrary relative precision. Admission x iff max(|x-lower|,|x-upper|)<=epsilon, conservatively enclosed. Display clamp [0,1], nearest-even 8-bit; output RGB only if both endpoint codes coincide in every channel. Otherwise mark unresolved. The original geometric expression and interval history remain available.
