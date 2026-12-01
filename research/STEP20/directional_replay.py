"""Step20: fixed geometry, separate directional color observer.
Original Step17 history, no incidence selection, adaptive support, new fit or search.
"""
import argparse, gzip, json, sys, zipfile
from fractions import Fraction as F
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP19"))
from adaptive_reclip import reasons
from observer_replay import EXPECTED,NAMES,EXPECTED_STATS,read_hits,training,empty
from band_holdout import D,W,H,NEAR,TARGET,FRAMES,FRONT,WIDTH,sha,camera,exact_camera,exact_ray,metrics,dot,display

def angle_key(v,w):
    """Signed cosine order with common target direction: sign and signed squared ratio."""
    n=dot(w,w)
    if n<=0:raise ValueError("undefined source direction")
    a=dot(v,w)
    return (1 if a>0 else -1 if a<0 else 0,F(a*a if a>=0 else -a*a,n))

def nearest_view(V,M,O,L,t,origins,frames):
    # X = O/L + t V/M. Positive common denominators cancel in cosine ordering.
    point=tuple(F(o,L)+t*F(v,M) for o,v in zip(O,V))
    candidates=[]
    for f in frames:
        B,K=origins[int(f)]
        w=tuple(x-F(b,K) for x,b in zip(point,B))
        if dot(w,w)==0:continue
        candidates.append((angle_key(V,w),-int(f)))
    return -max(candidates)[1] if candidates else None

def observe(hits,C,views,V,M,O,L,origins):
    """Fixed geometric group, select RGB from one nearest angular source view."""
    if not hits:return (0,np.nan,np.full(3,np.nan),(np.nan,np.nan)),np.nan,-1,0
    near=min(I[0] for I,j in hits)
    front=[(I,j) for I,j in hits if I[0]<=near+FRONT]
    far=max(I[1] for I,j in front);bounds=(float(near)/D,float(far)/D)
    if far-near>WIDTH:return (1,np.nan,np.full(3,np.nan),bounds),np.nan,-1,0
    t=(near+far)/2;depth=float(t)/D
    ix=np.asarray([j for I,j in front],dtype=np.int64)
    fs=np.unique(views[ix])
    f=nearest_view(V,M,O,L,t,origins,fs)
    if f is None:return (1,np.nan,np.full(3,np.nan),bounds),depth,-1,0
    chosen=ix[views[ix]==f];c=C[chosen]
    if np.max(c.max(axis=0)-c.min(axis=0))>.1:
        return (1,np.nan,np.full(3,np.nan),bounds),depth,f,len(chosen)
    # State 2/3 still describes the FIXED geometric front group, not color contributors.
    return (3 if len(fs)>=2 else 2,depth,c.mean(axis=0),bounds),depth,f,len(chosen)

def depth_scores(depth,zgt,mask):
    m=mask&np.isfinite(depth)
    out={"count":int(m.sum())}
    if np.any(m):
        e=np.abs(depth[m]-zgt[m])*1000
        out.update(median_depth_mm=float(np.median(e)),p90_depth_mm=float(np.percentile(e,90)))
    return out

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k.replace("_","-"),dest=k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    lookup,N,C,views=training(a.step6,a.patches)
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,(O,L),EK=exact_camera(meta,TARGET)
    origins={f:exact_camera(meta,f)[1] for f in FRAMES if f!=TARGET}
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    old={};replay={k:empty(len(pixels)) for k in NAMES};new={k:empty(len(pixels)) for k in NAMES}
    geom={k:np.full(len(pixels),np.nan) for k in NAMES}
    choice={k:np.full(len(pixels),-1,np.int16) for k in NAMES}
    count={k:np.zeros(len(pixels),np.int32) for k in NAMES}
    gate={k:np.zeros(len(pixels),np.uint8) for k in NAMES}
    stats={k:{x:0 for x in EXPECTED_STATS[k]} for k in NAMES}
    for k in NAMES:
        with np.load(getattr(a,k),allow_pickle=False) as z:
            if not np.array_equal(z["pixels"],pixels):raise ValueError("pixels")
            old[k]=tuple(z[x] for x in ("state","axial_depth","rgb","proxy_bounds"))
    with gzip.open(a.history,"rt",encoding="ascii") as f:
        for i,pix in enumerate(pixels):
            line=f.readline()
            if not line:raise ValueError("short history")
            rec=json.loads(line);hs=read_hits(rec,lookup,int(pix))
            if rec["overflow"]:
                for k in NAMES:replay[k][0][i]=new[k][0][i]=4;gate[k][i]=5
                continue
            V,M=exact_ray(ER,EK,int(pix))
            for k in NAMES:
                U=rec["unions"][k];st=stats[k]
                st["rays_with_components"]+=bool(U);st["rays_with_disconnected_union"]+=len(U)>1
                st["max_components"]=max(st["max_components"],len(U));st["total_patch_intervals"]+=len(hs[k])
                base=display(hs[k],C,views)
                pred,g,j,n=observe(hs[k],C,views,V,M,O,L,origins)
                for dst,src in ((replay[k],base),(new[k],pred)):
                    for field,val in zip(dst,src):field[i]=val
                geom[k][i]=g;choice[k][i]=j;count[k][i]=n;gate[k][i]=reasons(hs[k],C)
            if i%2048==0:print("Directional observer replay:",i,"/",len(pixels),flush=True)
        if f.readline():raise ValueError("extra history")
    if stats!=EXPECTED_STATS:raise ValueError("interval stats parity")
    for k in NAMES:
        for x,y in zip(replay[k],old[k]):
            if x.dtype!=y.dtype or not np.array_equal(x,y,equal_nan=True):raise ValueError("baseline parity "+k)
        if not np.array_equal(replay[k][3],new[k][3],equal_nan=True):raise ValueError("geometry bounds changed")
        a0=np.isin(old[k][0],[2,3]);a1=np.isin(new[k][0],[2,3]);both=a0&a1
        if np.any(a0&~a1):raise ValueError("unexpected lost admission")
        if not np.array_equal(old[k][1][a0],geom[k][a0]) or not np.array_equal(old[k][1][both],new[k][1][both]):raise ValueError("geometry depth changed")
        if not np.array_equal(np.isfinite(geom[k]),np.isin(gate[k],[1,3])):raise ValueError("geometry validity")
    a.out.mkdir(exist_ok=False)
    pred_sha={}
    for k,(s,d,c,bounds) in new.items():
        path=a.out/(k+"_directional.npz")
        with path.open("xb") as f:np.savez_compressed(f,pixels=pixels,state=s,axial_depth=d,rgb=c,proxy_bounds=bounds,geometry_depth=geom[k],geometry_valid=np.isfinite(geom[k]),color_valid=np.isin(s,[2,3]),selected_color_view=choice[k],selected_color_count=count[k],baseline_gate_reason=gate[k])
        pred_sha[k]=sha(path)
    # First target measurement access, after predictions saved.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    report={"scope":"Original Step17 fixed geometric front; nearest angular training-view color, exact signed cosine order, binary64 RGB; model-width validity not physical accuracy; development holdout.",
      "input_sha256":hashes,"target":TARGET,"queries":len(pixels),"baseline_array_parity":True,"interval_parity":True,"fixed_geometry_bounds_and_common_depth_parity":True,"prediction_sha256":pred_sha,"variants":{}}
    for k in NAMES:
        a0=np.isin(old[k][0],[2,3]);a1=np.isin(new[k][0],[2,3]);common=valid&a0&a1;gained=valid&~a0&a1
        report["variants"][k]={"baseline_gate_counts_full_grid":{str(j):int(np.sum(gate[k]==j)) for j in range(6)},
          "geometry_valid_crop":int(np.sum(valid&np.isfinite(geom[k]))),"foreground_admission_gained":int(gained.sum()),"foreground_admission_lost":int(np.sum(valid&a0&~a1)),
          "geometry_all_width_pass":depth_scores(geom[k],zgt,valid),"geometry_previously_color_rejected":depth_scores(geom[k],zgt,valid&~a0),
          "geometry_still_color_rejected":depth_scores(geom[k],zgt,valid&~a1),
          "color_view_counts_full_grid":{str(j):int(np.sum(choice[k]==j)) for j in [-1,*origins]},
          "baseline_own":metrics(old[k],zgt,c,valid),"directional_own":metrics(new[k],zgt,c,valid),
          "baseline_common":metrics(old[k],zgt,c,common),"directional_common":metrics(new[k],zgt,c,common),
          "newly_admitted":metrics(new[k],zgt,c,gained)}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
