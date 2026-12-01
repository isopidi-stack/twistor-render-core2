"""Step 11A: independent represented-value replay, no modifications to input archives."""
import argparse, hashlib, json
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import numpy as np

D, W, H = 100000, 480, 640
N = W*H

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024*1024), b""):
            h.update(b)
    return h.hexdigest()

def interp(x, knots, weights):
    if x <= knots[0]: return weights[0]
    if x >= knots[-1]: return weights[-1]
    for i in range(len(knots)-1):
        if x <= knots[i+1]:
            t=(x-knots[i])/(knots[i+1]-knots[i])
            return weights[i]*(1-t)+weights[i+1]*t
    raise AssertionError("interval")

def kan(u,v,sc,wi,wo):
    u,v=F(int(u))/F(float(sc[0])),F(int(v))/F(float(sc[1]))
    ki=[F(i,2) for i in range(-2,3)]
    ko=[F(3*i,4) for i in range(-2,3)]
    s=F(0)
    for j in range(3):
        a=[F(int(x),512) for x in wi[j,0]]
        b=[F(int(x),512) for x in wi[j,1]]
        c=[F(int(x),512) for x in wo[j]]
        s+=interp(interp(u,ki,a)+interp(v,ki,b),ko,c)
    return round(s*F(float(sc[2])))

def rotation_replay(uv,h,rho,pa,R):
    rr=[[F(float(x)) for x in row] for row in R]
    den=lcm(*(x.denominator for row in rr for x in row))
    A=[[int(x*den) for x in row] for row in rr]
    out=[]
    for i,(u,v) in enumerate(uv):
        q=[int(u),int(v),int(h[i])]
        out.append([int(pa[j])+round(F(sum(A[j][k]*q[k] for k in range(3)),den))+int(rho[i,j]) for j in range(3)])
    return np.array(out,dtype=np.int64)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--step6",type=Path,required=True)
    p.add_argument("--atlas",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.out.exists(): raise FileExistsError(args.out)
    hashes={k:sha(v) for k,v in [("step6",args.step6),("atlas",args.atlas)]}
    with np.load(args.atlas,allow_pickle=False) as z:
        # Stored XYZ and height are comparisons only, not decoder inputs.
        a={k:z[k] for k in z.files}
    ids=a["meso_cell_id"].astype(np.int64)
    M=len(ids)
    n=len(a["patch_anchors"])
    if M==0 or not np.array_equal(np.unique(ids),np.arange(n)): raise ValueError("patch identifiers")
    order=np.argsort(ids,kind="stable")
    split=np.split(order,np.flatnonzero(np.diff(ids[order]))+1)
    uv=a["fiber_coords"][:,:2]
    h=a["kan_h_residual"].astype(np.int64).copy()
    for j in range(n):
        if a["kan_active"][j]:
            sc=a["kan_scales"][j]
            if not np.all(np.isfinite(sc)) or np.any(sc<=0): raise ValueError("KAN scale")
            for i in split[j]:
                h[i]+=kan(*uv[i],sc,a["kan_w_in"][j],a["kan_w_out"][j])
    h_mismatch=int(np.count_nonzero(h!=a["fiber_coords"][:,2]))
    rec=np.empty((M,3),dtype=np.int64)
    for j,idx in enumerate(split):
        rec[idx]=rotation_replay(uv[idx],h[idx],a["fiber_residuals"][idx],a["patch_anchors"][j],a["patch_frames"][j])
    mismatch=int(np.count_nonzero(rec!=a["anchor_xyz"]))
    frames=a["frame_ids"].tolist()
    if frames!=[0,60,120,180,240,300,329]: raise ValueError("frame IDs")
    v=a["obs_view"].astype(np.int64); pix=a["obs_pix"].astype(np.int64); nid=a["obs_node_ids"].astype(np.int64)
    if not(len(v)==len(pix)==len(nid)) or np.any((v<0)|(v>=len(frames))) or np.any((pix<0)|(pix>=N)) or np.any((nid<0)|(nid>=M)): raise ValueError("handle range")
    if len(np.unique(v*N+pix))!=len(v) or len(np.unique(v*M+nid))!=len(v): raise ValueError("duplicate handles or view membership")
    points=np.empty((len(v),3),dtype=np.int64)
    rgb=np.empty_like(points)
    mask_mismatch=0; missing_crop_handles=0
    member=np.full((len(frames),M),-1,dtype=np.int64)
    with np.load(args.step6,allow_pickle=False) as s:
        for j,fid in enumerate(frames):
            idx=np.flatnonzero(v==j)
            xyz=s[f"xyz_int_{fid}"].reshape(N,3)
            c=s[f"rgb_int_{fid}"].reshape(N,3)
            mask=s[f"shoe_mask_{fid}"].reshape(N).astype(bool)
            points[idx]=xyz[pix[idx]]
            rgb[idx]=c[pix[idx]]
            mask_mismatch+=int(np.count_nonzero(~mask[pix[idx]]))
            missing_crop_handles+=int(np.count_nonzero(mask))-len(idx)
            member[j,nid[idx]]=idx
    # Exact squared distances under checked bounds.
    if np.any(np.abs(points.astype(object))>100000000): raise ValueError("coordinate bound")
    max_sq=np.zeros(M,dtype=np.int64)
    pair_edges=0
    for j in range(len(frames)):
        for k in range(j+1,len(frames)):
            keep=(member[j]>=0)&(member[k]>=0)
            delta=points[member[j,keep]]-points[member[k,keep]]
            max_sq[keep]=np.maximum(max_sq[keep],np.sum(delta*delta,axis=1))
            pair_edges+=int(keep.sum())
    hist=np.bincount(np.sum(member>=0,axis=0),minlength=8)
    held=frames.index(180)
    has_held=member[held]>=0
    has_train=np.any(np.delete(member,held,axis=0)>=0,axis=0)
    anchor_match_train=np.zeros(M,dtype=bool)
    for j in range(len(frames)):
        if j==held: continue
        keep=member[j]>=0
        anchor_match_train[keep]|=np.all(points[member[j,keep]]==a["anchor_xyz"][keep],axis=1)
    # Reconstruct missing observation deltas from the independent original Step6 arrays.
    # This is a NEW sidecar, not a claim that the historical atlas already contained them.
    obs_delta=points-a["anchor_xyz"][nid]
    rgb_mismatch=int(np.count_nonzero(rgb!=a["obs_rgb"]))
    args.out.mkdir(exist_ok=False)
    # If the mathematical predictor and recorded coordinates disagree, preserve that finding.
    # Do not invent corrections for changed arithmetic or label the exact replay a pass.
    side=args.out/"observation_residual_sidecar.npz"
    with side.open("xb") as f:
        np.savez_compressed(f,obs_xyz_residual=obs_delta,obs_node_ids=nid,obs_view=v,obs_pix=pix,
            obs_rgb=rgb,source_atlas_sha256=np.array(hashes["atlas"]))
    with np.load(side,allow_pickle=False) as z:
        check=np.array_equal(a["anchor_xyz"][z["obs_node_ids"]]+z["obs_xyz_residual"],points)
        exact_chain=np.array_equal(rec[z["obs_node_ids"]]+z["obs_xyz_residual"],points)
    report={
      "input_sha256":hashes,"canonical_anchors":M,"observations":len(v),
      "exact_rational_kan_height_mismatch_components":h_mismatch,
      "exact_dyadic_frame_xyz_mismatch_components":mismatch,
      "rgb_source_mismatch_components":rgb_mismatch,
      "nonforeground_handles":mask_mismatch,"missing_foreground_handle_count":missing_crop_handles,
      "retained_handle_multiplicity_histogram":{str(i):int(x) for i,x in enumerate(hist)},
      "retained_handle_pair_count":pair_edges,
      "retained_group_euclidean_diameter_over_8mm":int(np.sum(max_sq>800**2)),
      "retained_group_euclidean_diameter_over_4mm":int(np.sum(max_sq>400**2)),
      "max_retained_group_diameter_mm":float(np.sqrt(max_sq.max())/100),
      "anchors_with_heldout_handles":int(has_held.sum()),
      "heldout_only_retained_groups":int(np.sum(has_held&~has_train)),
      "mixed_heldout_groups_without_anchor_equal_to_retained_training_handle":int(np.sum(has_held&has_train&~anchor_match_train)),
      "new_observation_sidecar_replay_from_reference_anchors":bool(check),
      "new_observation_sidecar_replay_from_exact_decoded_anchors":bool(exact_chain),
      "sidecar_bytes":side.stat().st_size,"sidecar_sha256":sha(side),
      "qualification":"Exact interpretation of stored float32 entries as dyadic rationals is an alternative decoder, not proof that they are exact SO(3). Diameter audit covers retained crop handles only, not full pre-crop groups. Anchor equality does not prove absence of heldout influence. Sidecar is newly derived from Step6, not historical byte recovery."
    }
    with (args.out/"report.json").open("x",encoding="utf-8") as f: json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__": main()
