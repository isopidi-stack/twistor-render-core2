"""Step 12: training-view consistency ablation, not a certified renderer.
Reuse Step11 support-ball queries unchanged. Source observations remain immutable.
Frame180 is now a development holdout, not a blind external test.
"""
import argparse, json, sys, zipfile
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"STEP11"))
from ray_support_holdout import D,W,H,NEAR,sha,camera,ray_dirs,make_index,proxy_query

FRAMES=[0,60,120,180,240,300,329]

def classify_neighborhood(z, depths, center_distance, tolerance=.004, smooth=.004):
    """All depths are in the target camera axial coordinate, distances in meters.
    0 unresolved, 1 compatible candidate, 2 foreground conflict, 3 behind/occluded candidate.
    Not a calibrated sensor error enclosure.
    """
    out=np.zeros(len(z),dtype=np.uint8)
    good=(np.isfinite(z)&(z>NEAR)&np.all(np.isfinite(depths)&(depths>NEAR),axis=1))
    ii=np.flatnonzero(good)
    if not len(ii): return out
    lo=depths[ii].min(axis=1); hi=depths[ii].max(axis=1)
    p=z[ii]; stable=hi-lo<=smooth
    front=stable&(p<lo-tolerance)
    behind=stable&(p>hi+tolerance)
    compat=stable&~(front|behind)&(np.abs(p-depths[ii,4])<=tolerance)&(center_distance[ii]<=tolerance)
    out[ii[front]]=2
    out[ii[behind]]=3
    out[ii[compat]]=1
    return out

def compare_source(P, target, cam, tolerance, smooth):
    R,b,K=cam;fx,fy,cx,cy=K
    loc=(P-b)@R;z=-loc[:,2]
    with np.errstate(divide="ignore",invalid="ignore"):
        u=fx*loc[:,0]/z+cx
        v=cy-fy*loc[:,1]/z
    valid=(z>NEAR)&np.isfinite(u)&np.isfinite(v)&(u>=1)&(u<=W-2)&(v>=1)&(v<=H-2)
    ix=np.flatnonzero(valid)
    result=np.zeros(len(P),dtype=np.uint8)
    if len(ix)==0:return result
    ui=np.rint(u[ix]).astype(np.int64)
    vi=np.rint(v[ix]).astype(np.int64)
    dep=np.stack([target["depth"][vi+dy,ui+dx] for dy in (-1,0,1) for dx in (-1,0,1)],axis=1)
    center=target["points"][vi*W+ui]
    distance=np.linalg.norm(P[ix]-center,axis=1)
    result[ix]=classify_neighborhood(z[ix],dep,distance,tolerance,smooth)
    return result

def metrics(s,depth,pred,zgt,c,valid):
    admitted=valid&np.isin(s,[2,3])
    report={"state_counts":{str(i):int(np.sum(s==i)) for i in range(5)},
            "valid_crop":int(valid.sum()),"admitted_crop":int(admitted.sum()),
            "admitted_fraction":float(admitted.sum()/max(1,valid.sum()))}
    if np.any(admitted):
        dz=np.abs(depth[admitted]-zgt[admitted])*1000
        err=pred[admitted]-c[admitted];mse=float(np.mean(err**2))
        report.update(median_axial_depth_error_mm=float(np.median(dz)),
                      p90_axial_depth_error_mm=float(np.percentile(dz,90)),
                      rgb_mae=float(np.mean(np.abs(err))),
                      rgb_psnr_db=float(-10*np.log10(mse)) if mse>0 else None)
    return report

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--step6",type=Path,required=True)
    p.add_argument("--r3d",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--target",type=int,default=180,choices=FRAMES)
    p.add_argument("--stride",type=int,default=4)
    p.add_argument("--radius-mm",type=float,default=2)
    p.add_argument("--tolerance-mm",type=float,default=4)
    p.add_argument("--smooth-mm",type=float,default=4)
    p.add_argument("--cap",type=int,default=4096)
    a=p.parse_args()
    if a.out.exists(): raise FileExistsError(a.out)
    if not (1<=a.stride<=16 and .25<=a.radius_mm<=4 and .5<=a.tolerance_mm<=20 and .5<=a.smooth_mm<=20 and 1<=a.cap<=16384):raise ValueError("scope")
    train=[i for i in FRAMES if i!=a.target]
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    cams={f:camera(meta,f) for f in FRAMES}
    frames={}
    with np.load(a.step6,allow_pickle=False) as s:
        for f in train:
            P=s[f"xyz_int_{f}"].reshape(W*H,3).astype(float)/D
            C=s[f"rgb_int_{f}"].reshape(W*H,3).astype(float)/D
            R,b,_=cams[f];depth=-((P-b)@R)[:,2]
            good=(depth>NEAR)&np.all(np.isfinite(P),axis=1)&np.all((C>=0)&(C<=1),axis=1)
            frames[f]={"points":P,"colors":C,"depth":np.where(good,depth,np.nan).reshape(H,W),"good":good}
    a.out.mkdir(exist_ok=False)
    support=[];conflict=[];behind=[];base=[];pair_states={};counts=[]
    for f in train:
        P=frames[f]["points"]; good=frames[f]["good"]
        lab=[]
        for g in train:
            if g==f:continue
            labels=compare_source(P,frames[g],cams[g],a.tolerance_mm/1000,a.smooth_mm/1000)
            labels[~good]=0
            pair_states[f"f{f}_to_{g}"]=labels
            lab.append(labels)
        lab=np.stack(lab)
        s=(lab==1).sum(axis=0);c=(lab==2).sum(axis=0);o=(lab==3).sum(axis=0)
        support.append(s);conflict.append(c);behind.append(o);base.append(good)
        counts.append({"frame":f,"base":int(good.sum()),"one_or_more_supports":int(np.sum(good&(s>0))),"one_or_more_conflicts":int(np.sum(good&(c>0))),"support_and_conflict":int(np.sum(good&(s>0)&(c>0)))})
        print("Training-view consistency:",f,flush=True)
    evidence=a.out/"training_view_evidence.npz"
    with evidence.open("xb") as f:
        np.savez_compressed(f,frame_ids=np.asarray(train),**pair_states)
    support=np.concatenate(support);conflict=np.concatenate(conflict);base=np.concatenate(base)
    P=np.concatenate([frames[f]["points"] for f in train])
    C=np.concatenate([frames[f]["colors"] for f in train])
    V=np.repeat(train,W*H)
    R,b,K=cams[a.target]
    pixels=(np.arange(0,H,a.stride)[:,None]*W+np.arange(0,W,a.stride)[None,:]).ravel()
    dirs,axial=ray_dirs(R,K,pixels)
    variants={"baseline":base,"no_conflict":base&(conflict==0),
              "supported_no_conflict":base&(support>0)&(conflict==0)}
    predictions={};pred_hashes={}
    radius=a.radius_mm/1000
    for name,mask in variants.items():
        if not np.any(mask):
            n=len(pixels);result=(np.zeros(n,dtype=np.uint8),np.full(n,np.nan),np.full((n,3),np.nan),np.full((n,2),np.nan))
        else:
            delta=P[mask]-b
            result=proxy_query(delta,C[mask],V[mask],dirs,axial,make_index(delta,radius),radius,a.cap)
        path=a.out/(name+".npz")
        with path.open("xb") as f:
            np.savez_compressed(f,pixels=pixels,state=result[0],axial_depth=result[1],rgb=result[2],proxy_bounds=result[3])
        predictions[name]=result
        pred_hashes[name]=sha(path)
        print("Prediction saved:",name,int(mask.sum()),flush=True)
    # No target depth, RGB or evaluation mask accessed until all predictions are written.
    with np.load(a.step6,allow_pickle=False) as s:
        gt=s[f"xyz_int_{a.target}"].reshape(-1,3)[pixels].astype(float)/D
        c=s[f"rgb_int_{a.target}"].reshape(-1,3)[pixels].astype(float)/D
        crop=s[f"shoe_mask_{a.target}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    common=valid.copy()
    for result in predictions.values():common&=np.isin(result[0],[2,3])
    report={"scope":"Pose-conditioned development holdout, six training views, no target measurements in prediction; approximate proxy balls and experimental cross-view gates, not certified visibility.",
            "target":a.target,"training_frames":train,"queries":len(pixels),"stride":a.stride,"radius_mm":a.radius_mm,
            "tolerance_mm":a.tolerance_mm,"smooth_mm":a.smooth_mm,"candidate_cap":a.cap,
            "input_step6_sha256":sha(a.step6),"input_r3d_sha256":sha(a.r3d),
            "training_evidence_sha256":sha(evidence),"prediction_sha256":pred_hashes,
            "source_counts":counts,"common_crop_admitted":int(common.sum()),"variants":{}}
    for name,result in predictions.items():
        state,depth,pred,_=result
        report["variants"][name]={"source_points":int(variants[name].sum()),
            "own_admitted_metrics":metrics(state,depth,pred,zgt,c,valid),
            "common_admitted_metrics":metrics(state,depth,pred,zgt,c,common)}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
