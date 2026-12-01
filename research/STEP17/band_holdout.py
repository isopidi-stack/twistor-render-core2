"""Step17: exact rational tangent-square residual bands, matched zero-width control.
Only training observations form models; target measurements read after predictions.
Approximate angular broadphase; exact represented interval clipping; heuristic display.
"""
import argparse, gzip, json, sys, zipfile
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP16"))
from planar_holdout import D,W,H,NEAR,NEAR_INT,TARGET,FRAMES,CAP,sha,camera,exact_camera,exact_ray,make_index,metrics,dot

EXPECTED={
 "step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
 "r3d":"61a24fe02c08a18f69f039c8fd96bb701fae004971ab452bf074d7daf522862b",
 "patches":"213d9209c1305c6b5e480b1f63f7e5e23f7480657891bb1f1c1c3e692266ec36",
 "matched_ball":"9c5eead19dbbc88473fed6fff1c38578a700296c812bd95d36d63d0b39d86d16",
 "matched_disk":"2bde77f5d0aa3ccb9fddf5e630f4e1b28f26b000edb82d6a36a91f218feec17e"
}
HALF=200
FRONT=200
WIDTH=400
NMAX=51

def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])

def primitive(a):
    g=gcd(*a)
    if not g:raise ValueError("zero vector")
    return tuple(x//g for x in a),g

@lru_cache(maxsize=16384)
def basis(n):
    # n is primitive; tangent axes exactly orthogonal, not asserted unit.
    j=min(range(3),key=lambda k:abs(n[k]))
    axis=tuple(int(k==j) for k in range(3))
    u,_=primitive(cross(n,axis))
    v,_=primitive(cross(n,u))
    return u,v,HALF*isqrt(dot(u,u)),HALF*isqrt(dot(v,v))

def clip(I,A,B,low,high):
    """Restrict parameter interval to low <= A*t+B <= high, all exact."""
    if I is None:return None
    l,h=I
    if A==0:return I if low<=B<=high else None
    x,y=F(low-B,A),F(high-B,A)
    if x>y:x,y=y,x
    l=max(l,x);h=y if h is None else min(h,y)
    return (l,h) if l<=h else None

def hit_pair(O,L,V,M,p,n,lo,hi,near=NEAR_INT):
    """Return empirical band and zero-width plane on identical tangent square.
    O/L and V/M integer-coordinate ray; t is axial depth in integer units.
    lo/hi are integer normal-dot residual extrema, including zero.
    """
    n,g=primitive(n)
    if lo%g or hi%g or not lo<=0<=hi:raise ValueError("residual extrema")
    lo//=g;hi//=g
    q=tuple(L*x-o for x,o in zip(p,O))
    den=L*M
    A=L*dot(n,V);B=-M*dot(n,q)
    I=clip((F(near),None),A,B,lo*den,hi*den)
    if I is None:return None,None
    u,v,hu,hv=basis(n)
    for k,h in ((u,hu),(v,hv)):
        I=clip(I,L*dot(k,V),-M*dot(k,q),-h*den,h*den)
        if I is None:return None,None
    if I[1] is None:raise AssertionError("bounded orthogonal support")
    Z=clip(I,A,B,0,0)
    return I,Z

def union(intervals):
    out=[]
    for l,h in sorted(intervals):
        if out and l<=out[-1][1]:out[-1]=(out[-1][0],max(h,out[-1][1]))
        else:out.append((l,h))
    return out

def display(hits,C,views):
    """Same rule for both variants. Model display, not physical visibility."""
    if not hits:return 0,np.nan,np.full(3,np.nan),(np.nan,np.nan)
    nearest=min(I[0] for I,k in hits)
    front=[(I,k) for I,k in hits if I[0]<=nearest+FRONT]
    far=max(I[1] for I,k in front)
    bounds=(float(nearest)/D,float(far)/D)
    ix=np.asarray([k for I,k in front],dtype=np.int64)
    c=C[ix]
    if far-nearest>WIDTH or np.max(c.max(axis=0)-c.min(axis=0))>.1:
        return 1,np.nan,np.full(3,np.nan),bounds
    return (3 if len(np.unique(views[ix]))>=2 else 2),float((nearest+far)/2)/D,c.mean(axis=0),bounds

def load_training(step6,patches):
    train=[f for f in FRAMES if f!=TARGET]
    with np.load(patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=train:raise ValueError("patch frame IDs")
        handles=z["source_flat_index"];P=z["centers"];N=z["normals"]
    if not all(np.issubdtype(x.dtype,np.signedinteger) for x in (handles,P,N)):raise ValueError("integer patch arrays")
    if handles.shape!=(1280040,) or P.shape!=(len(handles),3) or N.shape!=P.shape:raise ValueError("patch shape")
    if np.any(handles<0) or np.any(handles>=len(train)*W*H) or np.any(handles[1:]<=handles[:-1]):raise ValueError("source handles")
    if np.any(P<-1000000) or np.any(P>1000000):raise ValueError("coordinate bound")
    if np.any(N<-5120000) or np.any(N>5120000) or np.any(np.all(N==0,axis=1)):raise ValueError("normal bound")
    lows=np.zeros(len(P),np.int64);highs=np.zeros(len(P),np.int64);C=np.empty((len(P),3));views=np.empty(len(P),np.int64)
    with np.load(step6,allow_pickle=False) as s:
        for j,f in enumerate(train):
            ix=np.flatnonzero(handles//(W*H)==j);pix=handles[ix]%(W*H);y,x=pix//W,pix%W
            if np.any((y<1)|(y>=H-1)|(x<1)|(x>=W-1)):raise ValueError("edge patch")
            a=s[f"xyz_int_{f}"]
            if not np.issubdtype(a.dtype,np.integer) or np.any(a<-1000000) or np.any(a>1000000):raise ValueError("training XYZ")
            a=a.reshape(H,W,3).astype(np.int64)
            if not np.array_equal(P[ix],a[y,x]):raise ValueError("center parity")
            n=np.cross(a[y,x+1]-a[y,x-1],a[y+1,x]-a[y-1,x])
            if not np.array_equal(N[ix],n):raise ValueError("normal parity")
            for dy in (-1,0,1):
                for dx in (-1,0,1):
                    diff=a[y+dy,x+dx]-P[ix]
                    if np.any(np.sum(diff*diff,axis=1)>800**2):raise ValueError("neighbor radius")
                    rr=np.sum(diff*n,axis=1)
                    lows[ix]=np.minimum(lows[ix],rr);highs[ix]=np.maximum(highs[ix],rr)
            # float-free normal residual bound with arbitrary-precision integer squares.
            for k in ix:
                nn=dot(tuple(map(int,N[k])),tuple(map(int,N[k])))
                if max(abs(int(lows[k])),abs(int(highs[k])))**2>NMAX*NMAX*nn:raise ValueError("band exceeds broadphase bound")
            C[ix]=s[f"rgb_int_{f}"].reshape(W*H,3)[pix].astype(float)/D
            views[ix]=f
            print("Reconciled training plane bands:",f,len(ix),flush=True)
    if not np.all(np.isfinite(C)&(C>=0)&(C<=1)):raise ValueError("RGB")
    return handles,P,N,lows,highs,C,views

def serialize(I):return [str(x) for x in I]
def predict(handles,P,N,lows,highs,C,views,R,K,O,L,pixels,out):
    b=np.array([float(F(x,L))/D for x in O])
    # Square halfwidths <=2mm; normal band <=.51mm; circumsphere <3mm.
    bins=make_index(P.astype(float)/D-b,.00300001)
    names=("square_zero","square_band")
    results={k:(np.zeros(len(pixels),np.uint8),np.full(len(pixels),np.nan),np.full((len(pixels),3),np.nan),np.full((len(pixels),2),np.nan)) for k in names}
    stats={k:{"rays_with_components":0,"rays_with_disconnected_union":0,"max_components":0,"total_patch_intervals":0} for k in names}
    path=out/"interval_history.jsonl.gz"
    with gzip.open(path,"xt",encoding="ascii") as f:
        for start in range(0,len(pixels),128):
            rays=[exact_ray(R,K,int(pix)) for pix in pixels[start:start+128]]
            dirs=np.array([[float(F(x,m)) for x in v] for v,m in rays]);dirs/=np.linalg.norm(dirs,axis=1)[:,None]
            candidates=[[] for _ in rays];overflow=np.zeros(len(rays),bool);cumulative=np.zeros(len(rays),np.int64)
            for ids,tree,chord in bins:
                lengths=np.asarray(tree.query_ball_point(dirs,chord,return_length=True,workers=1))
                cumulative+=lengths;overflow|=cumulative>CAP
                ok=np.flatnonzero(~overflow)
                if len(ok):
                    lists=tree.query_ball_point(dirs[ok],chord,workers=1)
                    for j,ls in zip(ok,lists):
                        if len(ls):candidates[j].append(ids[np.asarray(ls,dtype=np.int64)])
            for j,(v,m) in enumerate(rays):
                i=start+j;record={"pixel":int(pixels[i]),"overflow":bool(overflow[j]),"patch_intervals":[],"unions":{}}
                if overflow[j]:
                    for k in names:results[k][0][i]=4
                else:
                    hs={k:[] for k in names}
                    if candidates[j]:
                        for k in np.concatenate(candidates[j]):
                            k=int(k)
                            B,Z=hit_pair(O,L,v,m,tuple(map(int,P[k])),tuple(map(int,N[k])),int(lows[k]),int(highs[k]))
                            if B is None:continue
                            hs["square_band"].append((B,k))
                            if Z is not None:hs["square_zero"].append((Z,k))
                            record["patch_intervals"].append([int(handles[k]),serialize(B),serialize(Z) if Z is not None else None])
                    for k in names:
                        I=union([x for x,_ in hs[k]])
                        record["unions"][k]=[serialize(x) for x in I]
                        stats[k]["rays_with_components"]+=bool(I)
                        stats[k]["rays_with_disconnected_union"]+=len(I)>1
                        stats[k]["max_components"]=max(stats[k]["max_components"],len(I))
                        stats[k]["total_patch_intervals"]+=len(hs[k])
                        s,d,c,bounds=display(hs[k],C,views)
                        results[k][0][i]=s;results[k][1][i]=d;results[k][2][i]=c;results[k][3][i]=bounds
                f.write(json.dumps(record,separators=(",",":"))+"\n")
            if start%2048==0:print("Exact band rays:",start,"/",len(pixels),flush=True)
    return results,stats,sha(path)

def main():
    ap=argparse.ArgumentParser()
    for key in (*EXPECTED,"out"):ap.add_argument("--"+key.replace("_","-"),dest=key,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("unexpected input identity")
    train=[f for f in FRAMES if f!=TARGET]
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,(O,L),EK=exact_camera(meta,TARGET)
    handles,P,N,lows,highs,C,views=load_training(a.step6,a.patches)
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    a.out.mkdir(exist_ok=False)
    with (a.out/"residual_extrema.npz").open("xb") as f:
        np.savez_compressed(f,source_flat_index=handles,normal_dot_min=lows,normal_dot_max=highs)
    res,stats,history_sha=predict(handles,P,N,lows,highs,C,views,ER,EK,O,L,pixels,a.out)
    pred_sha={}
    for k,(s,d,c,bounds) in res.items():
        path=a.out/(k+".npz")
        with path.open("xb") as f:np.savez_compressed(f,pixels=pixels,state=s,axial_depth=d,rgb=c,proxy_bounds=bounds)
        pred_sha[k]=sha(path)
    for k in ("matched_ball","matched_disk"):
        with np.load(getattr(a,k),allow_pickle=False) as z:
            if not np.array_equal(pixels,z["pixels"]):raise ValueError("historical pixel grid")
            res[k]=tuple(z[x] for x in ("state","axial_depth","rgb","proxy_bounds"))
    # All new predictions saved before reading target data.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    paired=valid.copy()
    for k in ("square_zero","square_band"):paired &= np.isin(res[k][0],[2,3])
    common=paired.copy()
    for k in ("matched_ball","matched_disk"):common &= np.isin(res[k][0],[2,3])
    report={"scope":"Training-only represented tangent-square bands, approximate broadphase, exact rational narrowphase and union, heuristic display; no certified physical bounds or blind validation.",
      "input_sha256":hashes,"target":TARGET,"training_frames":train,"queries":len(pixels),"patches":len(P),"stride":4,"tangent_halfwidth_mm":2,"normal_bound_guard_mm":.51,"front_mm":2,"front_width_gate_mm":4,"rgb_range_gate":.1,"cap":CAP,
      "interval_history_sha256":history_sha,"residual_extrema_sha256":sha(a.out/"residual_extrema.npz"),"prediction_sha256":pred_sha,"interval_stats":stats,
      "common_square_pair":int(paired.sum()),"common_all_four":int(common.sum()),"variants":{}}
    for k,result in res.items():
        report["variants"][k]={"own":metrics(result,zgt,c,valid),"common_all":metrics(result,zgt,c,common)}
        if k.startswith("square_"):report["variants"][k]["common_square_pair"]=metrics(result,zgt,c,paired)
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
