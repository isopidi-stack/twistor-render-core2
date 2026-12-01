"""Step21B: exact rational per-view affine chart feasibility.
Training-only chart fit; internal spatial interpolation, NOT novel-view rendering.
No target180 measurement or calibration access. No mutation of source arrays.
"""
import argparse, gzip, hashlib, json
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import numpy as np

D=100000; W=480; H=640
FRAMES=(0,60,120,240,300,329)
EXPECTED={"step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
          "patches":"213d9209c1305c6b5e480b1f63f7e5e23f7480657891bb1f1c1c3e692266ec36"}
SCALES=(800,1600)
MIN_TRAIN=16
SUPPORT=200

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def coeff(a,b,c):
    d=lcm(a.denominator,b.denominator,c.denominator)
    return tuple(int(x*d) for x in (a,b,c))+(d,)

def fit(rows):
    """Exact least squares for h=a*u+b*v+c. Constant uses same rows."""
    n=len(rows)
    if n==0:raise ValueError("empty fit")
    su=sv=sh=suu=suv=svv=suh=svh=0
    for u,v,h in rows:
        su+=u;sv+=v;sh+=h;suu+=u*u;suv+=u*v;svv+=v*v;suh+=u*h;svh+=v*h
    A=n*suu-su*su;B=n*suv-su*sv;C=n*svv-sv*sv
    X=n*suh-su*sh;Y=n*svh-sv*sh
    det=A*C-B*B
    if det<0:raise AssertionError("negative Gram determinant")
    if not det:return None
    a=F(X*C-Y*B,det);b=F(A*Y-B*X,det)
    return coeff(F(0),F(0),F(sh,n)),coeff(a,b,(F(sh)-a*su-b*sv)/n)

def residual(m,u,v,h):
    a,b,c,d=m
    return d*h-a*u-b*v-c

def axis_order(N):
    # Exact coordinate permutation. Not a normal estimate or unit quaternion fit.
    s=[sum(abs(int(x)) for x in N[:,j]) for j in range(3)]
    h=max(range(3),key=lambda j:(s[j],-j))
    return tuple(j for j in range(3) if j!=h)+(h,)

def supported(u,v,grid):
    a,b=u//SUPPORT,v//SUPPORT
    return any(abs(u-x)<=SUPPORT and abs(v-y)<=SUPPORT
               for i in range(a-1,a+2) for j in range(b-1,b+2)
               for x,y in grid.get((i,j),()))

def footprint(rows):
    grid={}
    for u,v in rows:grid.setdefault((u//SUPPORT,v//SUPPORT),[]).append((u,v))
    return grid

def groups(P,view,indices,cell):
    xyz=P[indices]//cell
    keys=np.column_stack((view[indices],xyz))
    order=np.lexsort((keys[:,3],keys[:,2],keys[:,1],keys[:,0]))
    keys=keys[order];idx=indices[order]
    edges=np.r_[0,np.flatnonzero(np.any(keys[1:]!=keys[:-1],axis=1))+1,len(idx)]
    for a,b in zip(edges[:-1],edges[1:]):
        if b>a:yield tuple(map(int,keys[a])),idx[a:b]

def local_rows(P,ix,key,axes,cell):
    base=np.asarray(key[1:],dtype=np.int64)*cell
    return [tuple(map(int,row)) for row in (P[ix]-base)[:,axes]]

def scores(e,mask):
    a=e[mask]
    if len(a)==0:return {"count":0}
    if not np.all(np.isfinite(a)):raise ValueError("invalid score mask")
    x=np.abs(a)/100
    return {"count":len(a),"mae_mm":float(x.mean()),"median_abs_mm":float(np.median(x)),
            "p90_abs_mm":float(np.percentile(x,90)),"rmse_mm":float(np.sqrt(np.mean(x*x))),
            "max_abs_mm":float(x.max())}

def run_scale(P,N,handles,view,train,cell,out):
    model=out/("charts_"+str(cell//100)+"mm.jsonl.gz")
    ti=np.flatnonzero(train);vi=np.flatnonzero(~train)
    te=np.full((2,len(P)),np.nan);ve=np.full_like(te,np.nan)
    covered=np.zeros(len(P),bool);mapped=np.zeros(len(P),bool)
    band=np.zeros((2,len(P)),bool);fitted=np.zeros(len(P),bool)
    cnt={"training_groups":0,"too_small_groups":0,"rank_deficient_groups":0,"fitted_charts":0,"fitted_train_samples":0}
    # All chart axes, coefficients, support and extrema use only fit rows.
    with gzip.open(model,"xt",encoding="ascii") as f:
        for key,ix in groups(P,view,ti,cell):
            cnt["training_groups"]+=1
            if len(ix)<MIN_TRAIN:
                cnt["too_small_groups"]+=1;continue
            axes=axis_order(N[ix]);rows=local_rows(P,ix,key,axes,cell);mods=fit(rows)
            if mods is None:
                cnt["rank_deficient_groups"]+=1;continue
            rr=[[residual(m,*p) for p in rows] for m in mods]
            for j,(m,r) in enumerate(zip(mods,rr)):
                if sum(r)!=0:raise AssertionError("intercept normal equation")
                if j==1 and any(sum(x[k]*y for x,y in zip(rows,r)) for k in (0,1)):raise AssertionError("slope normal equations")
                te[j,ix]=np.asarray([float(F(v,m[3])) for v in r])
            rec={"key":key,"axes":axes,"coefficients":mods,"residual_extrema":[[min(r),max(r)] for r in rr],
                 "samples":[[int(handles[k]),u,v,rc,ra] for k,(u,v,h),rc,ra in zip(ix,rows,*rr)]}
            f.write(json.dumps(rec,separators=(",",":"))+"\n")
            fitted[ix]=True;cnt["fitted_charts"]+=1;cnt["fitted_train_samples"]+=len(ix)
    # Reopen serialized chart authority; independently reconstruct original fit centers.
    # No heldout height evaluation until fit archive is closed and hashed.
    model_hash=sha(model);models={};replayed=np.zeros(len(P),bool)
    with gzip.open(model,"rt",encoding="ascii") as f:
        for line in f:
            r=json.loads(line);key=tuple(r["key"]);axes=tuple(r["axes"]);mods=r["coefficients"]
            if key in models or sorted(axes)!=[0,1,2] or any(m[3]<=0 for m in mods):raise ValueError("model record")
            rows=r["samples"];ids=np.asarray([x[0] for x in rows],np.int64)
            ix=np.searchsorted(handles,ids)
            if np.any(ix>=len(handles)) or not np.array_equal(handles[ix],ids):raise ValueError("replay handle")
            if len(np.unique(ix))!=len(ix) or np.any(replayed[ix]) or not np.all(train[ix]):raise ValueError("replay split")
            actual=local_rows(P,ix,key,axes,cell)
            if np.any(view[ix]!=key[0]) or np.any(P[ix]//cell!=np.array(key[1:])):raise ValueError("replay chart")
            for j,m in enumerate(mods):
                aa,bb,cc,dd=m
                rs=[p[3+j] for p in rows]
                if [min(rs),max(rs)]!=r["residual_extrema"][j]:raise ValueError("extrema parity")
                for (_,u,v,*_),q,rr in zip(rows,actual,rs):
                    h,rem=divmod(aa*u+bb*v+cc+rr,dd)
                    if rem or (u,v,h)!=q:raise ValueError("exact training replay")
            replayed[ix]=True
            models[key]=(axes,mods,r["residual_extrema"],ix)
    if not np.array_equal(replayed,fitted):raise ValueError("training replay count")
    for key,ix in groups(P,view,vi,cell):
        if key not in models:continue
        axes,mods,ext,fit_ix=models[key];rows=local_rows(P,ix,key,axes,cell)
        grid=footprint([p[:2] for p in local_rows(P,fit_ix,key,axes,cell)])
        mapped[ix]=True
        covered[ix]=[supported(u,v,grid) for u,v,h in rows]
        for j,m in enumerate(mods):
            rr=[residual(m,*p) for p in rows]
            ve[j,ix]=[float(F(v,m[3])) for v in rr]
            l,h=ext[j];band[j,ix]=[l<=v<=h for v in rr]
    result={**cnt,"training_samples":len(ti),"validation_samples":len(vi),
            "exact_training_replay_samples":int(replayed.sum()),"model_sha256":model_hash,"model_bytes":model.stat().st_size,
            "validation_chart_mapped":int(mapped.sum()),"validation_footprint_supported":int(covered.sum()),
            "validation_unmapped":int(len(vi)-mapped.sum()),"validation_mapped_outside_footprint":int(mapped.sum()-covered.sum()),
            "models":{}}
    for j,k in enumerate(("constant","affine")):
        result["models"][k]={"train":scores(te[j],fitted),"validation_mapped":scores(ve[j],mapped),
             "validation_supported":scores(ve[j],covered),"validation_supported_inside_train_extrema":int(np.sum(band[j]&covered))}
    pred=out/("diagnostics_"+str(cell//100)+"mm.npz")
    with pred.open("xb") as f:np.savez_compressed(f,source_flat_index=handles,fit_split=train,fit_eligible=fitted,
            validation_mapped=mapped,validation_supported=covered,validation_height_residual_units=ve,
            validation_inside_train_extrema=band)
    result["diagnostics_sha256"]=sha(pred)
    return result,ve,covered

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    with np.load(a.patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=list(FRAMES):raise ValueError("frame IDs")
        handles=z["source_flat_index"];P=z["centers"];N=z["normals"]
    if handles.shape!=(1280040,) or P.shape!=(len(handles),3) or N.shape!=P.shape:raise ValueError("shape")
    if not all(np.issubdtype(x.dtype,np.signedinteger) for x in (handles,P,N)):raise ValueError("dtype")
    if np.any(handles<0) or np.any(handles>=len(FRAMES)*W*H) or np.any(handles[1:]<=handles[:-1]):raise ValueError("handles")
    if np.any(P<-1000000) or np.any(P>1000000) or np.any(np.all(N==0,axis=1)):raise ValueError("geometry")
    view=handles//(W*H);pix=handles%(W*H)
    with np.load(a.step6,allow_pickle=False) as z:
        for j,f in enumerate(FRAMES):
            ix=np.flatnonzero(view==j)
            if not np.array_equal(P[ix],z[f"xyz_int_{f}"].reshape(-1,3)[pix[ix]]):raise ValueError("source center parity")
    # Fixed within-training pixel phase. Neighboring data are correlated, and upstream
    # plane eligibility used nearby observations; this is not an independent test.
    train=((pix//W+pix%W)%4)!=0
    a.out.mkdir(exist_ok=False)
    report={"scope":"Exact represented integer-coordinate affine fit, per-source world-cell charts; internal conditional interpolation diagnostic, no target180 measurement or ray evaluation.",
            "input_sha256":hashes,"source_frames":FRAMES,"source_centers":len(P),"fit_split":"(row+column)%4 != 0",
            "min_fit_samples":MIN_TRAIN,"support_halfwidth_mm":SUPPORT/100,"scales":{}}
    vals={};masks={}
    for cell in SCALES:
        k=str(cell//100);r,v,m=run_scale(P,N,handles,view,train,cell,a.out)
        report["scales"][k]=r;vals[k]=v;masks[k]=m
        print("Chart scale complete:",k,"mm",r["fitted_charts"],flush=True)
    # Height axes may differ by cell scale. Matched sample identities, not matched height observable.
    common=masks["8"]&masks["16"]
    report["common_supported_samples"]=int(common.sum())
    report["common_supported_height_diagnostics"]={k:{n:scores(v[j],common) for j,n in enumerate(("constant","affine"))} for k,v in vals.items()}
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
