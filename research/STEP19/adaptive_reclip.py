"""Step19: exact subset re-clipping of persistent Step17 intervals.
Only tangent footprint changes; no incidence preference, new fit or candidate search.
"""
import argparse, gzip, json, sys, zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP18"))
from observer_replay import EXPECTED as OLD_EXPECTED,NAMES,EXPECTED_STATS,read_hits,training,empty
from band_holdout import D,W,H,NEAR,TARGET,FRONT,WIDTH,sha,camera,exact_camera,exact_ray,metrics,dot,union,display,primitive,basis,clip

EXPECTED={**OLD_EXPECTED,"extrema":"4ff6199c257708e4ded570e2c03b840b292274d0e80985e8fbd9077a2e447806"}

def radius(n,lo,hi):
    """Predeclared heuristic based on normal-distance band width, not curvature."""
    nn=dot(n,n)
    if nn<=0 or not lo<=0<=hi:raise ValueError("normal/extrema")
    w2=(hi-lo)**2
    if w2<=100*nn:return 200
    if w2<=625*nn:return 150
    return 100

def subclip(I,O,L,V,M,p,n,half):
    if I is None:return None
    if half not in (100,150,200):raise ValueError("halfwidth")
    if half==200:return I # exact unchanged-domain control
    n,_=primitive(n)
    u,v,hu,hv=basis(n)
    q=tuple(L*x-o for x,o in zip(p,O));den=L*M
    for a,h in ((u,hu),(v,hv)):
        h=h*half//200
        I=clip(I,L*dot(a,V),-M*dot(a,q),-h*den,h*den)
        if I is None:return None
    return I

def reasons(hits,C):
    """0=no hit, 1=pass, 2=width only, 3=RGB only, 4=both; 5=overflow."""
    if not hits:return 0
    first=min(I[0] for I,k in hits)
    front=[(I,k) for I,k in hits if I[0]<=first+FRONT]
    width=max(I[1] for I,k in front)-first>WIDTH
    c=C[np.asarray([k for I,k in front],dtype=np.int64)]
    color=np.max(c.max(axis=0)-c.min(axis=0))>.1
    return 4 if width and color else 2 if width else 3 if color else 1

def intersection(a,b):
    if a is None or b is None:return None
    l,h=max(a[0],b[0]),min(a[1],b[1])
    return (l,h) if l<=h else None

def serial(i):return [str(x) for x in i] if i is not None else None

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k.replace("_","-"),dest=k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identity mismatch")
    lookup,N,C,views=training(a.step6,a.patches)
    with np.load(a.patches,allow_pickle=False) as z:
        handles=z["source_flat_index"];P=z["centers"]
    with np.load(a.extrema,allow_pickle=False) as z:
        if not np.array_equal(handles,z["source_flat_index"]):raise ValueError("extrema handle parity")
        lo,hi=z["normal_dot_min"],z["normal_dot_max"]
    if P.shape!=N.shape or lo.shape!=handles.shape or hi.shape!=handles.shape:raise ValueError("shapes")
    if not all(np.issubdtype(x.dtype,np.signedinteger) for x in (P,lo,hi)):raise ValueError("types")
    half=np.array([radius(tuple(map(int,n)),int(l),int(h)) for n,l,h in zip(N,lo,hi)],np.int16)
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,(O,L),EK=exact_camera(meta,TARGET)
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    original={}
    for k in NAMES:
        with np.load(getattr(a,k),allow_pickle=False) as z:
            if not np.array_equal(z["pixels"],pixels):raise ValueError("pixels")
            original[k]=tuple(z[x] for x in ("state","axial_depth","rgb","proxy_bounds"))
    policies=("baseline","adaptive")
    result={p:{k:empty(len(pixels)) for k in NAMES} for p in policies}
    gate={p:{k:np.zeros(len(pixels),np.uint8) for k in NAMES} for p in policies}
    def newstats():return dict(rays_with_components=0,rays_with_disconnected_union=0,max_components=0,total_patch_intervals=0)
    stats={p:{k:newstats() for k in NAMES} for p in policies}
    changed={k:0 for k in NAMES};removed={k:0 for k in NAMES}
    a.out.mkdir(exist_ok=False)
    history=a.out/"adaptive_history.jsonl.gz"
    with gzip.open(a.history,"rt",encoding="ascii") as f,gzip.open(history,"xt",encoding="ascii") as out:
        for i,pix in enumerate(pixels):
            line=f.readline()
            if not line:raise ValueError("short history")
            record=json.loads(line);hs=read_hits(record,lookup,int(pix))
            rec={"pixel":int(pix),"overflow":record["overflow"],"patch_intervals":[],"unions":{}}
            if record["overflow"]:
                for p in policies:
                    for k in NAMES:result[p][k][0][i]=4;gate[p][k][i]=5
                out.write(json.dumps(rec,separators=(",",":"))+"\n");continue
            V,M=exact_ray(ER,EK,int(pix));sub={k:[] for k in NAMES}
            zeros={j:I for I,j in hs["square_zero"]}
            for B,j in hs["square_band"]:
                Q=subclip(B,O,L,V,M,tuple(map(int,P[j])),tuple(map(int,N[j])),int(half[j]))
                Z=zeros.get(j);Z2=intersection(Z,Q)
                if Q is not None:
                    if not B[0]<=Q[0]<=Q[1]<=B[1]:raise ValueError("subset")
                    sub["square_band"].append((Q,j))
                    if Z2 is not None:sub["square_zero"].append((Z2,j))
                    rec["patch_intervals"].append([int(handles[j]),serial(Q),serial(Z2)])
                for k,x,y in (("square_band",B,Q),("square_zero",Z,Z2)):
                    if x!=y:changed[k]+=1
                    if x is not None and y is None:removed[k]+=1
            for p,hits in (("baseline",hs),("adaptive",sub)):
                for k in NAMES:
                    I=union([x for x,j in hits[k]])
                    st=stats[p][k];st["rays_with_components"]+=bool(I);st["rays_with_disconnected_union"]+=len(I)>1
                    st["max_components"]=max(st["max_components"],len(I));st["total_patch_intervals"]+=len(hits[k])
                    if p=="adaptive":rec["unions"][k]=[serial(x) for x in I]
                    s,d,c,bounds=display(hits[k],C,views)
                    dst=result[p][k];dst[0][i]=s;dst[1][i]=d;dst[2][i]=c;dst[3][i]=bounds
                    gate[p][k][i]=reasons(hits[k],C)
            out.write(json.dumps(rec,separators=(",",":"))+"\n")
            if i%2048==0:print("Subset replay:",i,"/",len(pixels),flush=True)
        if f.readline():raise ValueError("extra history")
    if stats["baseline"]!=EXPECTED_STATS:raise ValueError("baseline interval statistics")
    for k in NAMES:
        for x,y in zip(result["baseline"][k],original[k]):
            if x.dtype!=y.dtype or not np.array_equal(x,y,equal_nan=True):raise ValueError("baseline parity "+k)
    pred={}
    for k,(s,d,c,bounds) in result["adaptive"].items():
        path=a.out/(k+"_adaptive.npz")
        with path.open("xb") as f:np.savez_compressed(f,pixels=pixels,state=s,axial_depth=d,rgb=c,proxy_bounds=bounds,gate_reason=gate["adaptive"][k],baseline_gate_reason=gate["baseline"][k])
        pred[k]=sha(path)
    # First target measurement access after new predictions and history saved.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    report={"scope":"Exact subset re-clipping of enumerated Step17 intervals; residual-adaptive square footprint only; approximate original broadphase, heuristic display, development holdout, no physical bounds.",
      "input_sha256":hashes,"baseline_array_parity":True,"baseline_interval_parity":True,"queries":len(pixels),"target":TARGET,
      "rule":"normal width <=0.10mm:2mm; <=0.25mm:1.5mm; otherwise 1mm",
      "patch_halfwidth_counts":{str(h/100):int(np.sum(half==h)) for h in (100,150,200)},
      "adaptive_history_sha256":sha(history),"prediction_sha256":pred,"interval_stats":stats,"changed_intervals":changed,"removed_intervals":removed,
      "gate_reason_labels":["no_hit","pass","width_only","rgb_only","both","overflow"],"variants":{}}
    for k in NAMES:
        old,new=result["baseline"][k],result["adaptive"][k];a0=np.isin(old[0],[2,3]);a1=np.isin(new[0],[2,3]);common=valid&a0&a1
        g0,g1=gate["baseline"][k],gate["adaptive"][k]
        report["variants"][k]={"foreground_admission_gained":int(np.sum(valid&~a0&a1)),"foreground_admission_lost":int(np.sum(valid&a0&~a1)),
          "full_grid_gate_transition":[[int(np.sum((g0==i)&(g1==j))) for j in range(6)] for i in range(6)],
          "crop_gate_transition":[[int(np.sum(valid&(g0==i)&(g1==j))) for j in range(6)] for i in range(6)],
          "baseline_own":metrics(old,zgt,c,valid),"adaptive_own":metrics(new,zgt,c,valid),"baseline_common":metrics(old,zgt,c,common),"adaptive_common":metrics(new,zgt,c,common)}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
