# API quick reference

    const a = require('./argon.js').engine();
    const q = a.Q; // q(1n,3n) = exact rational
    const c = a.C; // c(realRational,imagRational)
    const X = a.event([q(0n),q(0n),q(0n)],q(0n));
    const pi = [c(q(1n)),c()];
    const Z = a.ray(X,pi);
    console.log(a.nullRay(Z));
    console.log(a.stringify(a.recoverEvent(a.plane(X))));

Rational input is a pair of BigInts with positive denominator, preferably constructed by Q. decimal("0.1") and binary64(0.1) mean different represented inputs. binary64 converts the numeric value exactly but not the sign of zero or original lexical bytes. Keep original input bytes separately when needed. Complex values are pairs of rationals. Matrices are nested row arrays; dag conjugate transpose. All examples use consistent finite chart H_MINUS_CT_I.

Geometry: event, H, plane, ray, nullRay, nullPlane, direction, plucker, chart (pivot 0..5 = 01,02,03,12,13,23), recoverEvent, translation, shear, transportChain, reverseChain, h, same (projective equality), frame, relation, unrelation, metric, crossRatio, lift, recoverLift, quaternion, pose, lorentz. pose takes xyzw quaternion rationals and translation b. The returned M,N are homogeneous representatives with product nI. lorentz takes exact complex determinant-one 2x2 matrix and spinor; Doppler requires physical normalization. Low-level arithmetic helpers are exposed for reproducible derivations. They expect valid shapes and types and are not a hardened untrusted-input validator.

Capture: camera={...a.pose(q,b),K:[fx,fy,cx,cy]}; all quantities rational. pixelRay is axial, not unit. encodeDepth(P,u,v,camera,D) accepts exact BigInt XYZ numerator; decodeDepth restores it. differences(a,shape,axes,true) is inverse. packResidual/unpackResidual uses two-bit alphabet with arbitrary integer escape text and canonical pad. hierarchyAddress gives integer cell addresses with common origin. project and visibility return candidates, not certified correspondences. cliqueGroups(points,views,edges,limit) expects already reciprocal edges as input; checks distinct views and exact pairwise Euclidean diameter. decodeGroups recovers all points. encodeLocal/decodeLocal take integer point, integer anchor and integer quaternion.

Capture example:

    const camera={...a.pose([q(0n),q(0n),q(0n),q(1n)],
       [q(0n),q(0n),q(0n)]),K:[q(400n),q(400n),q(0n),q(0n)]};
    const input={width:1,height:1,denominator:100000n,
      frames:[{id:0,timestamp:q(0n),camera,
        xyz:[[0n,0n,-20000n]],rgb:[[100000n,0n,0n]]}]};
    const payload=a.encodeCapture(input);
    const restored=a.decodeCapture(a.decodeState(a.encodeState(payload)));

All geometry and RGB samples are supplied; no depth inference from RGB. RGB values are caller-supplied integer attributes, no physical radiance meaning presumed. Only documented capture fields are retained. Metadata not in this contract must be preserved separately. encodeAtlas(points,patches,assignment,groups) takes canonical integer anchor points, patch entries {anchor,quaternion}, one patch ID per point, optional cliqueGroups output. decodeAtlas restores anchors and optional XYZ observations; RGB, masks, camera and correspondence provenance remain separate and must be retained externally. Both API paths have fresh small serialized replay tests. No real shoe input processed in the consolidated module.

Optical example:

    const src={center:[q(0n),q(0n),q(2n)],
      axis:[q(0n),q(0n),q(1n)],
      width:q(1n,3n),length:q(1n,2n),weight:q(3n),
      color:[q(0n),q(1n),q(1n)]};
    const obs=a.observe(X,pi,[src],{intervals:4,end:q(4n)});
    console.log(obs.history.approximateEndpoints);
    const next=a.refineObservation(obs,[src],{intervals:16,end:q(4n)});

The interval strings are exact integer endpoints on the 2^-192 grid; approximateEndpoints is display only. order [T,R,G,B]. observe retains the represented event, spinor, sources and cell history. refineObservation compares the source expression and domain and intersects raw intervals; use only trusted engine-produced evidence. observeFrame accepts an explicit spinor array. renderFrame(X,spinors,sources,width,height,options) produces observations and admitted linear RGB byte triples or null per unresolved pixel. It is a reference renderer, not image-to-geometry inverse or a novel-view captured-surface renderer.

dualHistory(f,g,matrices) gives forward and backward vectors and pairings. observerClosure(observers,transports) returns finite complex basis and annihilation predicate. exactAdmission(x,target,eps) uses rational absolute error; optics.admission tests an interval against a rational proposed value and tolerance. encodeState/decodeState use a reserved $argonInteger tag for BigInts; intended for trusted generated objects, not arbitrary third-party JSON, no general integrity or authentication guarantee. stringify is human-readable and not type-recoverable on its own.

Run selftest.js for deterministic exact controls. The suite counts compound assertions, not individual low-level arithmetic operations or independent certification tests.
