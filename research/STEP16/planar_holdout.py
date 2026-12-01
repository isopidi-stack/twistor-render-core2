"""Step16: training-only rational planar disks; approximate broadphase, exact represented narrowphase.
No target measurements before predictions; no deletion, raster splats or Z-buffer.
"""
import argparse, json, sys, zipfile
from pathlib import Path
from fractions import Fraction as F
from math import lcm
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP11"))
from ray_support_holdout import D,W,H,NEAR,sha,camera,ray_dirs,make_index,proxy_query

FRAMES=[0,60,120,180,240,300,329]
TARGET=180
RADIUS=200
NEAR_INT=5000
LAYER=200
CAP=4096
EXPECTED={
 "step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
 "r3d":"61a24fe02c08a18f69f039c8fd96bb701fae004971ab452bf074d7daf522862b",
 "evidence":"9e09856e1f3962e626b42c37fc6db4e5eeff10e8f41c4e49d9723a79710f42bc"
}

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def common(v):
    d=lcm(*(x.denominator for x in v))
    return tuple(int(x*d) for x in v),d

def exact_camera(meta,f):
    x,y,z,w,*b=map(lambda x:F(float(x)),meta["poses"][f])
    n=x*x+y*y+z*z+w*w
    if n<=0: raise ValueError("zero quaternion")
    R=((1-2*(y*y+z*z)/n,2*(x*y-z*w)/n,2*(x*z+y*w)/n),
       (2*(x*y+z*w)/n,1-2*(x*x+z*z)/n,2*(y*z-x*w)/n),
       (2*(x*z-y*w)/n,2*(y*z+x*w)/n,1-2*(x*x+y*y)/n))
    K=tuple(F(float(x))*F(2,3) for x in meta["perFrameIntrinsicCoeffs"][f])
    if min(K[:2])<=0: raise ValueError("intrinsics")
    return R,common([x*D for x in b]),K

def exact_ray(R,K,pix):
    fx,fy,cx,cy=K
    v=((pix%W-cx)/fx,-(pix//W-cy)/fy,F(-1))
    return common([dot(row,v) for row in R])

def disk_hit(O,L,V,M,p,n,r=RADIUS,near=NEAR_INT):
    """O/L origin in integer coordinate units; V/M axial direction; t in integer units.
    p,n integer triples. Return exact rational isolated root, None, or 'coplanar'.
    """
    q=tuple(L*x-o for x,o in zip(p,O))
    den=dot(n,V); num=dot(n,q)
    if den==0:
        if num!=0:return None
        # Exact closest point on forward ray; if it hits the disk, retain unresolved.
        t=max(F(near),F(M*dot(q,V),L*dot(V,V)))
        offset=tuple(F(-x,L)+F(v,M)*t for x,v in zip(q,V))
        return "coplanar" if dot(offset,offset)<=r*r else None
    t=F(num*M,den*L)
    if t<near:return None
    offset=tuple(v*num-x*den for v,x in zip(V,q))
    if dot(offset,offset)>r*r*(L*den)**2:return None
    return t

def fit_disks(P,good):
    """Integer central secant plane through original center. Conservative experimental gates,
    not physical curvature bounds. All nine training pixels must pass no-conflict policy.
    """
    p=P.reshape(H,W,3); g=good.reshape(H,W)
    center=p[1:-1,1:-1]
    u=p[1:-1,2:]-p[1:-1,:-2];v=p[2:,1:-1]-p[:-2,1:-1]
    n=np.cross(u,v)
    nn=np.linalg.norm(n.astype(float),axis=2)
    ok=nn>0
    # Squared distance gate exact under checked input bounds. Normal distance gate floating.
    for dy in (-1,0,1):
        for dx in (-1,0,1):
            diff=p[1+dy:H-1+dy,1+dx:W-1+dx]-center
            ok &= g[1+dy:H-1+dy,1+dx:W-1+dx]
            ok &= np.sum(diff*diff,axis=2)<=800**2
            dist_n=np.abs(np.sum(diff.astype(float)*n.astype(float),axis=2))
            ok &= dist_n<=50*nn
    mask=np.zeros((H,W),dtype=bool);mask[1:-1,1:-1]=ok
    normal=np.zeros((H,W,3),dtype=np.int64);normal[1:-1,1:-1]=n
    return mask.ravel(),normal.reshape(-1,3)

def disk_query(P,N,C,VIEWS,R,K,O,L,pixels,cap=CAP):
    b=np.array([float(F(x,L))/D for x in O])
    delta=P.astype(float)/D-b
    # Padded angular broadphase is approximate; no certified completeness claim.
    bins=make_index(delta,RADIUS/D+1e-8)
    n=len(pixels);state=np.zeros(n,np.uint8);depth=np.full(n,np.nan);rgb=np.full((n,3),np.nan);bounds=np.full((n,2),np.nan)
    hitcount=np.zeros(n,np.int32);coplanar=np.zeros(n,np.int32)
    for start in range(0,n,128):
        rays=[exact_ray(R,K,int(pix)) for pix in pixels[start:start+128]]
        dirs=np.array([[float(F(x,m)) for x in v] for v,m in rays])
        dirs/=np.linalg.norm(dirs,axis=1)[:,None]
        candidates=[[] for _ in rays];overflow=np.zeros(len(rays),bool);cumulative=np.zeros(len(rays),np.int64)
        for ids,tree,chord in bins:
            lengths=np.asarray(tree.query_ball_point(dirs,chord,return_length=True,workers=1))
            cumulative+=lengths;overflow|=cumulative>cap
            ok=np.flatnonzero(~overflow)
            if len(ok):
                lists=tree.query_ball_point(dirs[ok],chord,workers=1)
                for j,ls in zip(ok,lists):
                    if len(ls):candidates[j].append(ids[np.asarray(ls,dtype=np.int64)])
        for j,(v,m) in enumerate(rays):
            i=start+j
            if overflow[j]:state[i]=4;continue
            if not candidates[j]:continue
            hits=[]
            for k in np.concatenate(candidates[j]):
                t=disk_hit(O,L,v,m,tuple(map(int,P[k])),tuple(map(int,N[k])))
                if t=="coplanar":coplanar[i]+=1
                elif t is not None:hits.append((t,int(k)))
            hitcount[i]=len(hits)
            # Coplanarity is conservatively unresolved, even if farther than another hit.
            if coplanar[i]:state[i]=1;continue
            if not hits:continue
            lo=min(t for t,k in hits)
            front=[(t,k) for t,k in hits if t<=lo+LAYER]
            hi=max(t for t,k in front)
            ix=np.asarray([k for t,k in front],dtype=np.int64)
            bounds[i]=float(lo)/D,float(hi)/D
            col=C[ix]
            if np.max(col.max(axis=0)-col.min(axis=0))>.10:state[i]=1;continue
            state[i]=3 if len(np.unique(VIEWS[ix]))>=2 else 2
            depth[i]=float((lo+hi)/2)/D
            rgb[i]=col.mean(axis=0)
        if start%2048==0: print("Disk ray queries:",start,"/",n,flush=True)
    return (state,depth,rgb,bounds),hitcount,coplanar

def metrics(result,zgt,c,mask):
    s,d,p,_=result;admit=mask&np.isin(s,[2,3])
    out={"valid":int(mask.sum()),"admitted":int(admit.sum()),"coverage":float(admit.sum()/max(1,mask.sum())),
         "state_counts_full_grid":{str(i):int(np.sum(s==i)) for i in range(5)}}
    if np.any(admit):
        e=np.abs(d[admit]-zgt[admit])*1000;rgb=p[admit]-c[admit];mse=float(np.mean(rgb*rgb))
        out.update(median_depth_mm=float(np.median(e)),p90_depth_mm=float(np.percentile(e,90)),rgb_mae=float(np.mean(np.abs(rgb))),rgb_psnr_db=float(-10*np.log10(mse)) if mse>0 else None)
    return out

def main():
    ap=argparse.ArgumentParser()
    for key in ("step6","r3d","evidence","out"):ap.add_argument("--"+key,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("unexpected input digest; review before use")
    train=[x for x in FRAMES if x!=TARGET]
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,(O,L),EK=exact_camera(meta,TARGET)
    pp=[];cc=[];vv=[];nn=[];base=[];fit=[];counts=[]
    with np.load(a.step6,allow_pickle=False) as s,np.load(a.evidence,allow_pickle=False) as e:
        if e["frame_ids"].tolist()!=train:raise ValueError("training evidence frames")
        for f in train:
            raw=s[f"xyz_int_{f}"]
            if not np.issubdtype(raw.dtype,np.integer):raise ValueError("integer XYZ")
            P=raw.reshape(W*H,3).astype(np.int64)
            # Limits ensure all difference/cross/squared-distance operations fit int64.
            if np.any(P < -1000000) or np.any(P > 1000000):raise ValueError("coordinate range")
            C=s[f"rgb_int_{f}"].reshape(W*H,3).astype(float)/D
            Ri,bi,_=camera(meta,f);depth=-((P.astype(float)/D-bi)@Ri)[:,2]
            good=(depth>NEAR)&np.all(np.isfinite(C)&(C>=0)&(C<=1),axis=1)
            for g in train:
                if g==f:continue
                lab=e[f"f{f}_to_{g}"]
                if lab.shape!=(W*H,) or np.any((lab<0)|(lab>3)):raise ValueError("pair labels")
                good &= lab!=2
            mask,N=fit_disks(P,good)
            pp.append(P);cc.append(C);vv.append(np.full(W*H,f));nn.append(N);base.append(good);fit.append(mask)
            counts.append({"frame":f,"no_conflict":int(good.sum()),"planar_disks":int(mask.sum())})
            print("Fitted training frame:",counts[-1],flush=True)
    P=np.concatenate(pp);C=np.concatenate(cc);V=np.concatenate(vv);N=np.concatenate(nn)
    base=np.concatenate(base);fit=np.concatenate(fit)
    if int(base.sum())!=1496680:raise ValueError("Step12 no-conflict source count mismatch")
    if not np.any(fit):raise ValueError("no eligible patches")
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    dirs,axial=ray_dirs(R,K,pixels)
    a.out.mkdir(exist_ok=False)
    # Exact integer plane data and source handles retained; all original samples stay in Step6.
    with (a.out/"planar_patches.npz").open("xb") as f:
        np.savez_compressed(f,source_flat_index=np.flatnonzero(fit),frame_ids=np.array(train),centers=P[fit],normals=N[fit])
    results={};pred_hash={}
    for name,mask in (("no_conflict_ball",base),("matched_ball",fit)):
        delta=P[mask].astype(float)/D-b
        results[name]=proxy_query(delta,C[mask],V[mask],dirs,axial,make_index(delta,RADIUS/D),RADIUS/D,CAP)
        print("Ball prediction:",name,flush=True)
    results["matched_disk"],hits,coplanar=disk_query(P[fit],N[fit],C[fit],V[fit],ER,EK,O,L,pixels)
    for name,(state,depth,rgb,bounds) in results.items():
        path=a.out/(name+".npz")
        with path.open("xb") as f:
            fields=dict(pixels=pixels,state=state,axial_depth=depth,rgb=rgb,proxy_bounds=bounds)
            if name=="matched_disk":fields.update(isolated_hit_count=hits,coplanar_hit_count=coplanar)
            np.savez_compressed(f,**fields)
        pred_hash[name]=sha(path)
    # Match the old baseline archive and report parity explicitly (NPZ encoding can differ).
    # Target XYZ/RGB/crop first read only after all three predictions written.
    with np.load(a.step6,allow_pickle=False) as s:
        gt=s[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=s[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=s[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2]
    valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    common=valid.copy()
    for result in results.values():common &= np.isin(result[0],[2,3])
    paired=valid&np.isin(results["matched_ball"][0],[2,3])&np.isin(results["matched_disk"][0],[2,3])
    report={"scope":"Training-only planar disk diagnostic, exact rational represented narrowphase, approximate angular broadphase, binary64 fitting gates and RGB. No certified physical support, visibility or blind validation.",
      "input_sha256":hashes,"target":TARGET,"training_frames":train,"queries":len(pixels),"stride":4,"radius_mm":2,"fit_neighbor_radius_mm":8,"fit_plane_max_local_residual_mm":.5,"front_layer_mm":2,"rgb_range_gate":.10,"cap":CAP,
      "source_counts":counts,"patches_sha256":sha(a.out/"planar_patches.npz"),"predictions_sha256":pred_hash,
      "step12_no_conflict_reported_archive_hash_match":pred_hash["no_conflict_ball"]=="9a59bb863ea7c603222ec526b1de66840afcd9be86ce8c8ac49346223a73d59c",
      "common_all_three":int(common.sum()),"common_matched_pair":int(paired.sum()),"disk_multiple_isolated_hits":int(np.sum(hits>1)),"disk_coplanar_queries":int(np.sum(coplanar>0)),"variants":{}}
    for name,result in results.items():report["variants"][name]={"own":metrics(result,zgt,c,valid),"common_all":metrics(result,zgt,c,common),"common_matched_pair":metrics(result,zgt,c,paired)} if name!="no_conflict_ball" else {"own":metrics(result,zgt,c,valid),"common_all":metrics(result,zgt,c,common)}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
