"""Step21C: heldout rays through serialized per-view constant/affine charts.
Exact represented ray/support decisions; approximate shared angular broadphase.
No target XYZ/RGB/crop before predictions saved. No model refitting.
"""
import argparse,gzip,json,sys,zipfile
from fractions import Fraction as F
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP21B"))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP20"))
from affine_charts import fit,residual,footprint,sha,FRAMES,SUPPORT
from directional_replay import observe
from band_holdout import D,W,H,NEAR,NEAR_INT,TARGET,CAP,camera,exact_camera,exact_ray,make_index,metrics,clip

EXPECTED={"step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
 "r3d":"61a24fe02c08a18f69f039c8fd96bb701fae004971ab452bf074d7daf522862b",
 "patches":"213d9209c1305c6b5e480b1f63f7e5e23f7480657891bb1f1c1c3e692266ec36",
 "charts8":"5323a410032cfa1bb1c48aeb5f8ba415e04f6f2b284c4170588b20d185dfb919",
 "charts16":"2606f9484fef2ca958be8f8301cd234affda9f975e987f0b7d872e66aa81bd9b"}
COUNTS={800:(16344,741860),1600:(9560,912535)}
POLICIES=("constant","affine")

def solve(O,L,V,M,base,axes,m,cell,uv):
    """Exact graph root and source support indices; coplanar -> explicit intervals.
    Domain is union of closed +/-200 projected squares clipped to [0,cell]^2.
    """
    o=tuple(F(O[j],L)-base[j] for j in axes)
    v=tuple(F(V[j],M) for j in axes)
    a,b,c,d=m
    A=d*v[2]-a*v[0]-b*v[1]
    B=d*o[2]-a*o[0]-b*o[1]-c
    if A:
        t=-B/A
        if t<NEAR_INT:return []
        u,w=o[0]+t*v[0],o[1]+t*v[1]
        if not (0<=u<=cell and 0<=w<=cell):return []
        # Compare integers using a single denominator per coordinate.
        un,ud=u.numerator,u.denominator;wn,wd=w.numerator,w.denominator
        return [((t,t),i) for i,(x,y) in enumerate(uv)
                if abs(un-x*ud)<=SUPPORT*ud and abs(wn-y*wd)<=SUPPORT*wd]
    if B:return []
    hits=[]
    for i,(x,y) in enumerate(uv):
        I=(F(NEAR_INT),None)
        for j,z in enumerate((x,y)):
            I=clip(I,v[j],o[j],max(0,z-SUPPORT),min(cell,z+SUPPORT))
            if I is None:break
        if I is not None:
            if I[1] is None:raise AssertionError("unbounded coplanar chart")
            hits.append((I,i))
    return hits

def load(a,cell,path,P,N,handles,views):
    seen=np.zeros(len(P),bool);charts=[];centers=[];maxr2=F(0)
    with gzip.open(path,"rt",encoding="ascii") as f:
        for line in f:
            r=json.loads(line);key=r["key"];axes=r["axes"];mods=r["coefficients"]
            if len(key)!=4 or not 0<=key[0]<len(FRAMES) or sorted(axes)!=[0,1,2]:raise ValueError("chart key")
            base=tuple(int(x)*cell for x in key[1:])
            rows=r["samples"];ids=np.asarray([x[0] for x in rows],np.int64)
            ix=np.searchsorted(handles,ids)
            if np.any(ix>=len(handles)) or not np.array_equal(handles[ix],ids) or len(np.unique(ix))!=len(ix) or np.any(seen[ix]):raise ValueError("source identity")
            pix=ids%(W*H)
            if len(ix)<16 or np.any((pix//W+pix%W)%4==0) or np.any(views[ix]!=FRAMES[key[0]]) or np.any(P[ix]//cell!=np.array(key[1:])):raise ValueError("fit split or chart")
            actual=[tuple(map(int,p)) for p in (P[ix]-base)[:,axes]]
            if tuple(tuple(m) for m in mods)!=fit(actual):raise ValueError("coefficient fit parity")
            for j,m in enumerate(mods):
                rr=[residual(m,*p) for p in actual]
                if rr!=[p[3+j] for p in rows] or [min(rr),max(rr)]!=r["residual_extrema"][j]:raise ValueError("residual replay")
            uv=[tuple(p[:2]) for p in actual]
            if uv!=[tuple(p[1:3]) for p in rows]:raise ValueError("UV parity")
            seen[ix]=True
            # Shared bound encloses both graph models over entire closed UV cell.
            hh=[F(m[0]*u+m[1]*v+m[2],m[3]) for m in mods for u in (0,cell) for v in (0,cell)]
            h0,h1=min(hh),max(hh)
            mid=[F(cell,2),F(cell,2),(h0+h1)/2]
            xyz=[F(x) for x in base]
            for j,k in enumerate(axes):xyz[k]+=mid[j]
            rr=F(cell*cell,2)+(h1-h0)**2/4
            maxr2=max(maxr2,rr)
            centers.append([float(x)/D for x in xyz]);charts.append((base,axes,mods,uv,ix))
    if (len(charts),int(seen.sum()))!=COUNTS[cell]:raise ValueError("chart counts")
    return charts,np.array(centers),maxr2

def query(charts,centers,r2,C,views,ER,EK,O,L,origins,pixels,out,cell):
    # Rounded upward relative to represented exact radius; angular index itself approximate.
    radius=np.sqrt(float(r2))/D+1e-7
    b=np.array([float(F(x,L))/D for x in O])
    # Camera-inside bounds are handled by always including those charts.
    delta=centers-b;dist=np.linalg.norm(delta,axis=1)
    near=np.flatnonzero(dist<=radius);far=np.flatnonzero(dist>radius)
    bins=make_index(delta[far],radius) if len(far) else []
    n=len(pixels)
    pred={k:(np.zeros(n,np.uint8),np.full(n,np.nan),np.full((n,3),np.nan),np.full((n,2),np.nan)) for k in POLICIES}
    geom={k:np.full(n,np.nan) for k in POLICIES}
    stat={k:dict(patch_hits=0,hit_rays=0,coplanar_rays=0,overflow_rays=0) for k in POLICIES}
    hist=out/("history_"+str(cell//100)+"mm.jsonl.gz")
    with gzip.open(hist,"xt",encoding="ascii") as f:
        for start in range(0,n,128):
            rays=[exact_ray(ER,EK,int(p)) for p in pixels[start:start+128]]
            dirs=np.array([[float(F(x,m)) for x in v] for v,m in rays]);dirs/=np.linalg.norm(dirs,axis=1)[:,None]
            candidates=[[near] for _ in rays];counts=np.full(len(rays),len(near),np.int64)
            overflow=counts>CAP
            for ids,tree,chord in bins:
                counts+=np.asarray(tree.query_ball_point(dirs,chord,return_length=True,workers=1))
                overflow|=counts>CAP
                ok=np.flatnonzero(~overflow)
                if len(ok):
                    for j,ls in zip(ok,tree.query_ball_point(dirs[ok],chord,workers=1)):
                        if len(ls):candidates[j].append(far[ids[np.asarray(ls,np.int64)]])
            for j,(V,M) in enumerate(rays):
                i=start+j;rec={"pixel":int(pixels[i]),"candidate_overflow":bool(overflow[j]),"policies":{}}
                hits={k:[] for k in POLICIES};ov={k:bool(overflow[j]) for k in POLICIES}
                if not overflow[j]:
                    for chart in np.concatenate(candidates[j]):
                        base,axes,mods,uv,ix=charts[int(chart)]
                        for k,m in zip(POLICIES,mods):
                            if ov[k]:continue
                            h=solve(O,L,V,M,base,axes,m,cell,uv)
                            if len(hits[k])+len(h)>CAP:ov[k]=True;hits[k]=[];continue
                            hits[k].extend((I,int(ix[q])) for I,q in h)
                for k in POLICIES:
                    if ov[k]:
                        pred[k][0][i]=4;stat[k]["overflow_rays"]+=1
                        rec["policies"][k]={"overflow":True,"hits":[]}
                        continue
                    h=hits[k];stat[k]["patch_hits"]+=len(h);stat[k]["hit_rays"]+=bool(h)
                    stat[k]["coplanar_rays"]+=any(I[0]!=I[1] for I,q in h)
                    rec["policies"][k]={"overflow":False,"hits":[[int(q),str(I[0]),str(I[1])] for I,q in h]}
                    vals,g,_,_=observe(h,C,views,V,M,O,L,origins)
                    for dst,v in zip(pred[k],vals):dst[i]=v
                    geom[k][i]=g
                f.write(json.dumps(rec,separators=(",",":"))+"\n")
            if start%2048==0:print("Chart rays",cell//100,start,"/",n,flush=True)
    return pred,geom,stat,sha(hist),float(radius*1000)

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    with np.load(a.patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=list(FRAMES):raise ValueError("frames")
        handles=z["source_flat_index"];P=z["centers"];N=z["normals"]
    if handles.shape!=(1280040,) or P.shape!=(len(handles),3) or N.shape!=P.shape or np.any(handles[1:]<=handles[:-1]) or np.any(handles<0) or np.any(handles>=len(FRAMES)*W*H):raise ValueError("patches")
    views=np.asarray(FRAMES)[handles//(W*H)]
    C=np.empty((len(P),3))
    with np.load(a.step6,allow_pickle=False) as z:
        for f in FRAMES:
            ix=np.flatnonzero(views==f);pix=handles[ix]%(W*H)
            if not np.array_equal(P[ix],z[f"xyz_int_{f}"].reshape(-1,3)[pix]):raise ValueError("source parity")
            C[ix]=z[f"rgb_int_{f}"].reshape(-1,3)[pix].astype(float)/D
    if not np.all(np.isfinite(C)&(C>=0)&(C<=1)):raise ValueError("RGB")
    with zipfile.ZipFile(a.r3d) as z:meta=json.loads(z.read("metadata"))
    R,b,K=camera(meta,TARGET);ER,(O,L),EK=exact_camera(meta,TARGET)
    origins={f:exact_camera(meta,f)[1] for f in FRAMES}
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel()
    a.out.mkdir(exist_ok=False);allpred={};allgeom={};scales={}
    for cell,path in ((800,a.charts8),(1600,a.charts16)):
        charts,centers,r2=load(a,cell,path,P,N,handles,views)
        p,g,s,h,r=query(charts,centers,r2,C,views,ER,EK,O,L,origins,pixels,a.out,cell)
        k=str(cell//100);allpred[k]=p;allgeom[k]=g
        scales[k]={"chart_count":len(charts),"shared_broadphase_radius_mm":r,"history_sha256":h,"stats":s,"prediction_sha256":{}}
        for name,(state,depth,rgb,bounds) in p.items():
            dest=a.out/(k+"mm_"+name+".npz")
            with dest.open("xb") as f:np.savez_compressed(f,pixels=pixels,state=state,axial_depth=depth,rgb=rgb,proxy_bounds=bounds,geometry_depth=g[name])
            scales[k]["prediction_sha256"][name]=sha(dest)
    # Only now open target measurements.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    common=valid.copy();common_g=valid.copy()
    for k in allpred:
        for name in POLICIES:
            common &= np.isin(allpred[k][name][0],[2,3])
            common_g &= np.isfinite(allgeom[k][name])
    def depth_scores(g,mask):
        m=mask&np.isfinite(g);e=np.abs(g[m]-zgt[m])*1000
        return {"count":int(m.sum()),**({"median_mm":float(np.median(e)),"p90_mm":float(np.percentile(e,90))} if len(e) else {})}
    for k,p in allpred.items():
        pair=valid.copy();pairg=valid.copy()
        for name in POLICIES:pair &= np.isin(p[name][0],[2,3]);pairg &= np.isfinite(allgeom[k][name])
        scales[k]["common_pair_admitted"]=int(pair.sum());scales[k]["common_pair_geometry"]=int(pairg.sum())
        scales[k]["metrics"]={name:{"own":metrics(p[name],zgt,c,valid),"common_pair":metrics(p[name],zgt,c,pair),"common_all":metrics(p[name],zgt,c,common),
                "geometry_own":depth_scores(allgeom[k][name],valid),"geometry_common_pair":depth_scores(allgeom[k][name],pairg),"geometry_common_all":depth_scores(allgeom[k][name],common_g)} for name in POLICIES}
    report={"scope":"Serialized training-only constant/affine charts, exact represented ray/support intersections; approximate broadphase and heuristic observer, development target180, not physical qualification.",
            "input_sha256":hashes,"queries":len(pixels),"target":TARGET,"common_all_admitted":int(common.sum()),"common_all_geometry":int(common_g.sum()),"scales":scales}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
