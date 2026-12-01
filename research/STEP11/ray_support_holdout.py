"""Step 11B: calibrated six-view geometric ray-support diagnostic (not a certified surface renderer).
No seven-view atlas, held-out RGB/depth, correspondence graph or target mask is used to form predictions.
No raster splats, Z-buffer, hole filling or deletion of source points.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

D,W,H=100000,480,640
TRAIN=[0,60,120,240,300,329]
TARGET=180
NEAR=.05

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()

def camera(meta,fid):
    x,y,z,w,*b=map(float,meta["poses"][fid]); n=x*x+y*y+z*z+w*w
    if not n>0: raise ValueError("quaternion")
    R=np.array([[1-2*(y*y+z*z)/n,2*(x*y-z*w)/n,2*(x*z+y*w)/n],
        [2*(x*y+z*w)/n,1-2*(x*x+z*z)/n,2*(y*z-x*w)/n],
        [2*(x*z-y*w)/n,2*(y*z+x*w)/n,1-2*(x*x+y*y)/n]])
    K=np.array(meta["perFrameIntrinsicCoeffs"][fid],dtype=float)*(2/3)
    if not np.all(np.isfinite(K)) or min(K[:2])<=0: raise ValueError("intrinsics")
    return R,np.array(b),K

def ray_dirs(R,K,pixels):
    fx,fy,cx,cy=K
    local=np.column_stack(((pixels%W-cx)/fx,-(pixels//W-cy)/fy,-np.ones(len(pixels))))
    local/=np.linalg.norm(local,axis=1)[:,None]
    return local@R.T,-local[:,2]

def make_index(delta,radius):
    dist=np.linalg.norm(delta,axis=1)
    if not np.all(np.isfinite(dist)) or np.any(dist<=radius):
        raise ValueError("sample support includes target camera center; abort this model")
    unit=delta/dist[:,None]
    # Radial bins permit conservative angular candidate radii for fixed model balls.
    exponents=np.floor(np.log2(dist)).astype(int)
    bins=[]
    for exp in np.unique(exponents):
        ids=np.flatnonzero(exponents==exp)
        ratio=radius/float(dist[ids].min())
        chord=np.sqrt(2-2*np.sqrt(max(0,1-ratio*ratio)))+1e-12
        bins.append((ids,cKDTree(unit[ids]),chord))
    return bins

def proxy_query(delta,colors,views,direction,axial,bins,radius,cap):
    # State: 0 no support, 1 ambiguous, 2 single-view candidate, 3 multi-view candidate,
    # 4 resource overflow. Labels 2/3 are model-only, not certified physical visibility.
    count=len(direction)
    state=np.zeros(count,dtype=np.uint8)
    depth=np.full(count,np.nan)
    rgb=np.full((count,3),np.nan)
    bounds=np.full((count,2),np.nan)
    for start in range(0,count,128):
        dirs=direction[start:start+128]
        candidates=[[] for _ in dirs]
        overflow=np.zeros(len(dirs),dtype=bool)
        cumulative=np.zeros(len(dirs),dtype=np.int64)
        for ids,tree,chord in bins:
            lengths=np.asarray(tree.query_ball_point(dirs,chord,return_length=True,workers=1))
            cumulative+=lengths
            overflow|=cumulative>cap
            ok=np.flatnonzero(~overflow)
            if len(ok):
                lists=tree.query_ball_point(dirs[ok],chord,workers=1)
                for j,ls in zip(ok,lists):
                    if len(ls): candidates[j].append(ids[np.asarray(ls,dtype=np.int64)])
        for j,d in enumerate(dirs):
            i=start+j
            if overflow[j]:
                state[i]=4
                continue
            if not candidates[j]: continue
            ix=np.concatenate(candidates[j])
            v=delta[ix]
            center=v@d
            cross=np.cross(v,d)
            disc=radius*radius-np.sum(cross*cross,axis=1)
            hit=disc>=0
            ix=ix[hit]; center=center[hit]; root=np.sqrt(disc[hit])
            lo=np.maximum(center-root,NEAR/axial[i])
            hi=center+root
            hit=hi>=lo
            ix=ix[hit]; lo=lo[hit]; hi=hi[hit]
            if not len(ix): continue
            # First possible model surface distance lies between min lower and min upper
            # only under the stated hypothetical support-interval model.
            lower=lo.min()
            upper=hi.min()
            possible=lo<=upper
            ids=ix[possible]
            bounds[i]=[lower*axial[i],upper*axial[i]]
            col=colors[ids]
            if (upper-lower)*axial[i]>.004 or np.max(col.max(axis=0)-col.min(axis=0))>.10:
                state[i]=1
                continue
            state[i]=3 if len(np.unique(views[ids]))>=2 else 2
            depth[i]=(lower+upper)*.5*axial[i]
            rgb[i]=np.mean(col,axis=0)
    return state,depth,rgb,bounds

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--step6",type=Path,required=True)
    p.add_argument("--r3d",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--stride",type=int,default=4)
    p.add_argument("--radius-mm",type=float,default=2.)
    p.add_argument("--cap",type=int,default=4096)
    a=p.parse_args()
    if a.out.exists(): raise FileExistsError(a.out)
    if not 1<=a.stride<=16 or not .25<=a.radius_mm<=4 or not 1<=a.cap<=16384:
        raise ValueError("diagnostic scope")
    with zipfile.ZipFile(a.r3d) as z: meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET)
    pts=[]; rgb=[]; views=[]; admissions=[]
    # Only the six training frames are read here. Full calibrated trajectory is supplied,
    # so this is a pose-conditioned holdout, not independent pose estimation.
    with np.load(a.step6,allow_pickle=False) as s:
        for f in TRAIN:
            P=s[f"xyz_int_{f}"].reshape(-1,3).astype(float)/D
            C=s[f"rgb_int_{f}"].reshape(-1,3).astype(float)/D
            if len(P)!=W*H or len(C)!=W*H: raise ValueError("source shape")
            Ri,bi,_=camera(meta,f)
            depth=-((P-bi)@Ri)[:,2]
            good=(depth>NEAR)&np.all(np.isfinite(P),axis=1)&np.all((C>=0)&(C<=1),axis=1)
            pts.append(P[good]);rgb.append(C[good]);views.append(np.full(int(good.sum()),f))
            admissions.append({"frame":f,"used":int(good.sum()),"not_used":int((~good).sum())})
    delta=np.concatenate(pts)-b; colors=np.concatenate(rgb); source_views=np.concatenate(views)
    pixels=(np.arange(0,H,a.stride)[:,None]*W+np.arange(0,W,a.stride)[None,:]).ravel()
    dirs,axial=ray_dirs(R,K,pixels)
    radius=a.radius_mm/1000
    bins=make_index(delta,radius)
    state,depth,pred,bounds=proxy_query(delta,colors,source_views,dirs,axial,bins,radius,a.cap)
    a.out.mkdir(exist_ok=False)
    prediction=a.out/"predictions.npz"
    # Commit predictions before accessing the held-out target arrays.
    with prediction.open("xb") as f:
        np.savez_compressed(f,pixels=pixels,state=state,axial_depth=depth,rgb=pred,proxy_bounds=bounds)
    prediction_sha=sha(prediction)
    with np.load(a.step6,allow_pickle=False) as s:
        gt=s[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=s[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        mask=s[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2]
    valid=mask&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    admitted=valid&((state==2)|(state==3))
    result={
       "scope":"Calibrated six raw-view support-ball diagnostic, no atlas, no target depth/RGB in predictions. Binary64 approximate candidate search/intersections, not certified physical bounds; no surface/material fit.",
       "training_frames":TRAIN,"target_frame":TARGET,"training_admission":admissions,
       "stride":a.stride,"radius_mm":a.radius_mm,"candidate_cap_per_ray":a.cap,
       "depth_width_gate_mm":4,"rgb_range_gate":.10,
       "predictions_sha256":prediction_sha,"input_step6_sha256":sha(a.step6),"input_r3d_sha256":sha(a.r3d),
       "queries":len(pixels),"state_counts":{str(i):int(np.sum(state==i)) for i in range(5)},
       "foreground_crop_queries_valid":int(valid.sum()),"foreground_crop_admitted":int(admitted.sum()),
       "foreground_crop_admitted_fraction":float(admitted.sum()/max(1,valid.sum())),
       "foreground_crop_proxy_hit_fraction":float(np.sum(valid&np.isin(state,[1,2,3]))/max(1,valid.sum())),
    }
    if np.any(admitted):
        dz=np.abs(depth[admitted]-zgt[admitted])*1000
        err=pred[admitted]-c[admitted]
        mse=float(np.mean(err*err))
        result.update(median_axial_depth_error_mm=float(np.median(dz)),p90_axial_depth_error_mm=float(np.percentile(dz,90)),
            rgb_mae=float(np.mean(np.abs(err))),rgb_psnr_db=float(-10*np.log10(mse)) if mse>0 else None)
    with (a.out/"report.json").open("x",encoding="utf-8") as f: json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))
if __name__=="__main__": main()
