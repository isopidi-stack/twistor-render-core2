"""Step18: exact incidence classification and front-local observer ablation.
Replays saved Step17 intervals; no candidate search or intersection recomputation.
"""
import argparse, gzip, json, sys, zipfile
from fractions import Fraction as F
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP17"))
from band_holdout import D,W,H,NEAR,NEAR_INT,TARGET,FRAMES,CAP,FRONT,sha,camera,exact_camera,exact_ray,metrics,dot,union,display

EXPECTED={
 "step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
 "r3d":"61a24fe02c08a18f69f039c8fd96bb701fae004971ab452bf074d7daf522862b",
 "patches":"213d9209c1305c6b5e480b1f63f7e5e23f7480657891bb1f1c1c3e692266ec36",
 "history":"2f27a7f0bf77d9b6f8d3c942bfbd43d6c72cc7ac4bbff09ead569ce24b352874",
 "square_zero":"662e356d48b778accd0c1da7c748849ab7ebad389087373d0c7afeeabf1d8758",
 "square_band":"9b619762300add69ffa2a343aae069280914ee32285d08621ca79bcb48373c2b"
}
NAMES=("square_zero","square_band")
EXPECTED_STATS={
 "square_zero":{"rays_with_components":18909,"rays_with_disconnected_union":18862,"max_components":324,"total_patch_intervals":1181656},
 "square_band":{"rays_with_components":18912,"rays_with_disconnected_union":16876,"max_components":23,"total_patch_intervals":1198879}
}
def nongrazing(n,v):
    nn=dot(n,n);vv=dot(v,v)
    if nn<=0 or vv<=0:raise ValueError("zero vector")
    return 16*dot(n,v)**2>=nn*vv

def select(hits,flags):
    """Prefer nongrazing only inside original front window, with grazing fallback."""
    if not hits:return [],(0,0,0)
    first=min(I[0] for I,k in hits)
    front=[(I,k) for I,k in hits if I[0]<=first+FRONT]
    good=[(I,k) for I,k in front if flags[k]]
    return (good if good else front),(len(front),len(good),len(front)-len(good))

def interval(raw):
    if not isinstance(raw,list) or len(raw)!=2 or not all(isinstance(x,str) for x in raw):raise ValueError("interval")
    l,h=map(F,raw)
    if [str(l),str(h)]!=raw or not NEAR_INT<=l<=h:raise ValueError("interval canonicality")
    return l,h

def read_hits(record,lookup,pixel):
    if record["pixel"]!=pixel or type(record["overflow"]) is not bool:raise ValueError("pixel/overflow")
    rows=record["patch_intervals"]
    if len(rows)>CAP:raise ValueError("interval cap")
    hs={k:[] for k in NAMES}
    if record["overflow"]:
        if rows or record["unions"]:raise ValueError("overflow payload")
        return hs
    seen=set()
    for handle,b,z in rows:
        if type(handle) is not int or handle not in lookup or handle in seen:raise ValueError("handle")
        seen.add(handle);k=lookup[handle];B=interval(b)
        hs["square_band"].append((B,k))
        if z is not None:
            Z=interval(z)
            if not B[0]<=Z[0]<=Z[1]<=B[1]:raise ValueError("zero not contained")
            hs["square_zero"].append((Z,k))
    if set(record["unions"])!=set(NAMES):raise ValueError("union keys")
    for k in NAMES:
        if union([I for I,j in hs[k]])!=[interval(x) for x in record["unions"][k]]:raise ValueError("union parity")
    return hs

def training(step6,patches):
    train=[f for f in FRAMES if f!=TARGET]
    with np.load(patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=train:raise ValueError("frame IDs")
        handles=z["source_flat_index"];N=z["normals"]
    if handles.shape!=(1280040,) or N.shape!=(len(handles),3) or not all(np.issubdtype(a.dtype,np.signedinteger) for a in (handles,N)):raise ValueError("shape/type")
    if np.any(handles<0) or np.any(handles>=len(train)*W*H) or np.any(handles[1:]<=handles[:-1]):raise ValueError("handles")
    if np.any(np.all(N==0,axis=1)):raise ValueError("normals")
    C=np.empty((len(handles),3));views=np.empty(len(handles),np.int64)
    with np.load(step6,allow_pickle=False) as s:
        for j,f in enumerate(train):
            ix=np.flatnonzero(handles//(W*H)==j);pix=handles[ix]%(W*H)
            C[ix]=s[f"rgb_int_{f}"].reshape(W*H,3)[pix].astype(float)/D;views[ix]=f
    if not np.all(np.isfinite(C)&(C>=0)&(C<=1)):raise ValueError("RGB")
    return {int(h):i for i,h in enumerate(handles)},N,C,views

def empty(n):
    return np.zeros(n,np.uint8),np.full(n,np.nan),np.full((n,3),np.nan),np.full((n,2),np.nan)

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k.replace("_","-"),dest=k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    lookup,N,C,views=training(a.step6,a.patches)
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,_,EK=exact_camera(meta,TARGET)
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    originals={}
    for k in NAMES:
        with np.load(getattr(a,k),allow_pickle=False) as z:
            if not np.array_equal(z["pixels"],pixels):raise ValueError("pixels")
            originals[k]=tuple(z[x] for x in ("state","axial_depth","rgb","proxy_bounds"))
    replay={k:empty(len(pixels)) for k in NAMES}
    preferred={k:empty(len(pixels)) for k in NAMES}
    diagnostics={k:np.zeros((len(pixels),3),np.int32) for k in NAMES}
    stats={k:{x:0 for x in EXPECTED_STATS[k]} for k in NAMES}
    with gzip.open(a.history,"rt",encoding="ascii") as f:
        for i,pix in enumerate(pixels):
            line=f.readline()
            if not line:raise ValueError("short history")
            record=json.loads(line);hs=read_hits(record,lookup,int(pix))
            if record["overflow"]:
                for k in NAMES:replay[k][0][i]=preferred[k][0][i]=4
                continue
            v,_=exact_ray(ER,EK,int(pix))
            # Only classification; no broadphase or narrowphase calls.
            flags={k:nongrazing(tuple(map(int,N[k])),v) for I,k in hs["square_band"]}
            for k in NAMES:
                U=record["unions"][k];st=stats[k]
                st["rays_with_components"]+=bool(U);st["rays_with_disconnected_union"]+=len(U)>1
                st["max_components"]=max(st["max_components"],len(U));st["total_patch_intervals"]+=len(hs[k])
                chosen,diag=select(hs[k],flags);diagnostics[k][i]=diag
                for result,hits in ((replay[k],hs[k]),(preferred[k],chosen)):
                    s,d,c,bounds=display(hits,C,views)
                    result[0][i]=s;result[1][i]=d;result[2][i]=c;result[3][i]=bounds
            if i%2048==0:print("History replay:",i,"/",len(pixels),flush=True)
        if f.readline():raise ValueError("extra history rows")
    if stats!=EXPECTED_STATS:raise ValueError("aggregate interval parity")
    for k in NAMES:
        for field,x,y in zip(("state","depth","RGB","bounds"),replay[k],originals[k]):
            if x.dtype!=y.dtype or not np.array_equal(x,y,equal_nan=True):raise ValueError("baseline array parity: "+k+" "+field)
    a.out.mkdir(exist_ok=False)
    pred_sha={}
    for k,(s,d,c,bounds) in preferred.items():
        path=a.out/(k+"_incidence.npz")
        with path.open("xb") as f:np.savez_compressed(f,pixels=pixels,state=s,axial_depth=d,rgb=c,proxy_bounds=bounds,front_counts=diagnostics[k])
        pred_sha[k]=sha(path)
    # Target measurements only after replay, parity and new predictions saved.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    report={"scope":"Saved-history incidence preference within original front group; exact integer classification, heuristic display, pose-conditioned development holdout. No intersection recomputation, physical visibility proof or new capture validation.",
        "input_sha256":hashes,"queries":len(pixels),"target":TARGET,"baseline_array_parity":True,"union_and_interval_stats_parity":True,
        "incidence_squared_threshold":"1/16","prediction_sha256":pred_sha,"variants":{}}
    for k in NAMES:
        old,new=replay[k],preferred[k];a0=np.isin(old[0],[2,3]);a1=np.isin(new[0],[2,3]);common=valid&a0&a1
        x=diagnostics[k];mixed=(x[:,1]>0)&(x[:,2]>0);fallback=(x[:,0]>0)&(x[:,1]==0)
        report["variants"][k]={"front_mixed_rays":int(mixed.sum()),"grazing_only_fallback_rays":int(fallback.sum()),
            "foreground_admission_gained":int(np.sum(valid&~a0&a1)),"foreground_admission_lost":int(np.sum(valid&a0&~a1)),
            "full_grid_state_transition":[[int(np.sum((old[0]==i)&(new[0]==j))) for j in range(5)] for i in range(5)],
            "baseline_own":metrics(old,zgt,c,valid),"preferred_own":metrics(new,zgt,c,valid),
            "baseline_common":metrics(old,zgt,c,common),"preferred_common":metrics(new,zgt,c,common)}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
