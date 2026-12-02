"""Step21E: bounded exact spline correction and private tail localization.
No target180 access, ray queries or destructive filtering.
"""
import argparse,gzip,json,sys
from pathlib import Path
from fractions import Fraction as F
from math import lcm
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP21D"))
from spline_charts import features,spline_res,sse_le,spline_fit,sha,fit,residual,groups,local_rows,footprint,supported,scores,W,H,FRAMES,EXPECTED as BASE,COUNTS

EXPECTED={**BASE,
 "splines8":"05e0d4982e9118ae1893edbad649e0ba47dd26ba9e635ff6306cfd4e0bc4d3db",
 "splines16":"3b89d8b1760af515cfd97778b5283225de2ef31074bf6bfa95e20a4502ba5e9b",
 "diagnostics8":"e653beffbfd1c60881842a0f77518a9a73ceff3b99000f7be60de9f1346b254a",
 "diagnostics16":"8280f7b3bc59b5e076ddd624ecfee853ed497f3427a604763e961fce058ff99e"}
LIMIT=50 # 0.5 mm in 0.01mm coordinate units; development heuristic

def val(m,u,v,k):
    return F(sum(a*b for a,b in zip(m[:-1],features(u,v,k))),m[-1])

def lift(a):
    return (*a[:3],0,0,a[3])

def bound(a,m,cell):
    k=cell//2
    return max(abs(val(m,u,v,k)-val(lift(a),u,v,k))
               for u in (0,k,cell) for v in (0,k,cell))

def guarded(a,m,cell,limit=LIMIT):
    if limit<0:raise ValueError("negative limit")
    b=bound(a,m,cell);lam=min(F(1),F(limit)/b) if b else F(1)
    x=[(1-lam)*F(i,a[-1])+lam*F(j,m[-1]) for i,j in zip(lift(a)[:-1],m[:-1])]
    d=lcm(*(z.denominator for z in x));g=tuple(int(z*d) for z in x)+(d,)
    if bound(a,g,cell)!=lam*b or lam*b>limit:raise AssertionError("uniform correction bound")
    return g,lam,b

def run(P,N,handles,view,train,cell,apath,spath,dpath,out):
    k=cell//2;models={};seen=np.zeros(len(P),bool);full=np.zeros(len(P),bool)
    te=np.full((3,len(P)),np.nan);ve=np.full_like(te,np.nan)
    mapped=np.zeros(len(P),bool);covered=np.zeros(len(P),bool);inside=np.zeros((3,len(P)),bool)
    vfull=np.zeros(len(P),bool);limited=np.zeros(len(P),bool);vlimited=np.zeros(len(P),bool)
    bvals=[];lvals=[];tail=[]
    dest=out/f"guarded_{cell//100}mm.jsonl.gz"
    with gzip.open(apath,"rt",encoding="ascii") as af,gzip.open(spath,"rt",encoding="ascii") as sf,gzip.open(dest,"xt",encoding="ascii") as df:
        from itertools import zip_longest
        for al,sl in zip_longest(af,sf):
            if al is None or sl is None:raise ValueError("chart archive length")
            ar,sr=json.loads(al),json.loads(sl);key=tuple(ar["key"]);axes=tuple(ar["axes"])
            if key in models or sr["key"]!=ar["key"] or sr["axes"]!=ar["axes"] or sr["knot"]!=k:raise ValueError("chart identity")
            ids=np.asarray([x[0] for x in ar["samples"]],np.int64);ix=np.searchsorted(handles,ids)
            if np.any(ix>=len(handles)) or not np.array_equal(handles[ix],ids) or len(np.unique(ix))!=len(ix) or np.any(seen[ix]) or not np.all(train[ix]):raise ValueError("handle")
            if len(ix)<16 or np.any(view[ix]!=key[0]) or np.any(P[ix]//cell!=np.array(key[1:])):raise ValueError("cell")
            rows=local_rows(P,ix,key,axes,cell);old=fit(rows)
            if old is None or tuple(tuple(x) for x in ar["coefficients"])!=old:raise ValueError("affine parity")
            rr=[[residual(m,*p) for p in rows] for m in old]
            if [[int(handles[i]),u,v,rc,ra] for i,(u,v,h),rc,ra in zip(ix,rows,*rr)]!=ar["samples"] or [[min(r),max(r)] for r in rr]!=ar["residual_extrema"]:raise ValueError("affine residual parity")
            a=old[1];m,rank=spline_fit(rows,k,a);rs=[spline_res(m,*p,k) for p in rows]
            if tuple(sr["coefficients"])!=m or sr["full_rank"]!=rank or sr["samples"]!=[[int(handles[i]),u,v,z] for i,(u,v,h),z in zip(ix,rows,rs)] or sr["residual_extrema"]!=[min(rs),max(rs)]:raise ValueError("spline parity")
            g,lam,b=guarded(a,m,cell);rg=[spline_res(g,*p,k) for p in rows]
            if not sse_le(rs,m[-1],rg,g[-1]) or not sse_le(rg,g[-1],rr[1],a[-1]):raise AssertionError("SSE order")
            for j,(r,d) in enumerate(zip((rr[1],rs,rg),(a[-1],m[-1],g[-1]))):te[j,ix]=[float(F(z,d)) for z in r]
            seen[ix]=True;full[ix]=rank;limited[ix]=lam<1
            bvals.append(float(b)/100);lvals.append(float(lam))
            models[key]=(axes,a,m,tuple(ar["residual_extrema"][1]),tuple(sr["residual_extrema"]),ix,rank,lam,b)
            df.write(json.dumps({"key":key,"axes":axes,"knot":k,"coefficients":g,"lambda":str(lam),"original_departure":str(b),"residual_extrema":[min(rg),max(rg)],"samples":[[int(handles[i]),u,v,z] for i,(u,v,h),z in zip(ix,rows,rg)]},separators=(",",":"))+"\n")
    if (len(models),int(seen.sum()))!=COUNTS[cell][:2]:raise ValueError("fit count")
    digest=sha(dest);new={};replayed=np.zeros(len(P),bool)
    with gzip.open(dest,"rt",encoding="ascii") as f:
        for line in f:
            r=json.loads(line);key=tuple(r["key"]);axes,a,m,ae,me,ix,rank,lam,b=models[key];g=tuple(r["coefficients"])
            if key in new or tuple(r["axes"])!=axes or r["knot"]!=k or F(r["lambda"])!=lam or F(r["original_departure"])!=b or g!=guarded(a,m,cell)[0]:raise ValueError("guard replay")
            rows=r["samples"]
            if len(rows)!=len(ix) or [min(x[3] for x in rows),max(x[3] for x in rows)]!=r["residual_extrema"]:raise ValueError("residual replay")
            for i,(hid,u,v,z),p in zip(ix,rows,local_rows(P,ix,key,axes,cell)):
                h,rem=divmod(sum(x*y for x,y in zip(g[:-1],features(u,v,k)))+z,g[-1])
                if rem or hid!=int(handles[i]) or (u,v,h)!=p:raise ValueError("guard exact reconstruction")
            replayed[ix]=True;new[key]=(g,r["residual_extrema"])
    if not np.array_equal(seen,replayed) or len(new)!=len(models):raise ValueError("replay count")
    for key,ix in groups(P,view,np.flatnonzero(~train),cell):
        if key not in models:continue
        axes,a,m,ae,me,fi,rank,lam,b=models[key];g,ge=new[key]
        rows=local_rows(P,ix,key,axes,cell);grid=footprint([p[:2] for p in local_rows(P,fi,key,axes,cell)])
        ok=np.array([supported(u,v,grid) for u,v,h in rows],bool)
        mapped[ix]=True;covered[ix]=ok;vfull[ix]=rank;vlimited[ix]=lam<1
        for j,(model,ext) in enumerate(((lift(a),ae),(m,me),(g,ge))):
            r=[spline_res(model,*p,k) for p in rows]
            ve[j,ix]=[float(F(z,model[-1])) for z in r];inside[j,ix]=[ext[0]<=z<=ext[1] for z in r]
        # Private per-chart maximum and per-sample tail identity; no target data.
        if np.any(ok):
            loc=np.flatnonzero(ok);i=loc[np.argmax(np.abs(ve[1,ix[loc]]))]
            if abs(ve[1,ix[i]])>=1000:
                tail.append({"key":key,"axes":axes,"handle":int(handles[ix[i]]),"local_uvw":rows[i],
                  "fit_count":len(fi),"rank":rank,"lambda":str(lam),"departure_units":str(b),
                  "errors_mm":(ve[:,ix[i]]/100).tolist(),"affine":a,"spline":m,
                  "fit_uv_min":[min(p[j] for p in local_rows(P,fi,key,axes,cell)) for j in (0,1)],
                  "fit_uv_max":[max(p[j] for p in local_rows(P,fi,key,axes,cell)) for j in (0,1)]})
    if (int(mapped.sum()),int(covered.sum()))!=COUNTS[cell][2:]:raise ValueError("support parity")
    with np.load(dpath,allow_pickle=False) as z:
        checks={"source_flat_index":handles,"fit_split":train,"fit_eligible":seen,"fit_full_rank":full,"validation_mapped":mapped,"validation_supported":covered,"validation_full_rank":vfull,"validation_height_residual_units":ve[:2],"validation_inside_train_extrema":inside[:2]}
        for name,x in checks.items():
            y=z[name]
            if x.dtype!=y.dtype or not np.array_equal(x,y,equal_nan=True):raise ValueError("Step21D diagnostic parity "+name)
    # Float conversion only for scoring. Exact global correction bound proved above.
    res={"charts":len(models),"limited_charts":sum(x<1 for x in lvals),"limited_fit_samples":int(limited.sum()),"limited_validation_supported":int((covered&vlimited).sum()),
         "exact_training_replay_samples":int(replayed.sum()),"validation_supported":int(covered.sum()),
         "original_departure_max_mm":max(bvals),"original_departure_p99_mm":float(np.percentile(bvals,99)),
         "guarded_departure_upper_bound_mm":LIMIT/100,"model_sha256":digest,"model_bytes":dest.stat().st_size,
         "private_tail_chart_count":len(tail),"models":{}}
    for j,name in enumerate(("affine","spline","guarded")):
        res["models"][name]={"train":scores(te[j],seen),"validation_supported":scores(ve[j],covered),
            "validation_limited_supported":scores(ve[j],covered&vlimited),
            "validation_supported_inside_train_extrema":int((inside[j]&covered).sum()),
            "supported_error_over_10mm":int(np.sum(covered&(np.abs(ve[j])>1000)))}
    p=out/f"private_tail_{cell//100}mm.json"
    with p.open("x",encoding="ascii") as f:json.dump(sorted(tail,key=lambda x:-abs(x["errors_mm"][1])),f,indent=2)
    res["private_tail_sha256"]=sha(p)
    p=out/f"guarded_diagnostics_{cell//100}mm.npz"
    with p.open("xb") as f:np.savez_compressed(f,source_flat_index=handles,fit_split=train,fit_eligible=seen,fit_limited=limited,validation_mapped=mapped,validation_supported=covered,validation_limited=vlimited,validation_height_residual_units=ve,validation_inside_train_extrema=inside)
    res["diagnostics_sha256"]=sha(p)
    return res

def main():
    p=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    with np.load(a.patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=list(FRAMES):raise ValueError("frames")
        handles=z["source_flat_index"];P=z["centers"];N=z["normals"]
    if handles.shape!=(1280040,) or P.shape!=(len(handles),3) or N.shape!=P.shape or np.any(handles[1:]<=handles[:-1]) or np.any(handles<0) or np.any(handles>=len(FRAMES)*W*H):raise ValueError("patches")
    view=handles//(W*H);pix=handles%(W*H)
    with np.load(a.step6,allow_pickle=False) as z:
        for j,f in enumerate(FRAMES):
            ix=np.flatnonzero(view==j)
            if not np.array_equal(P[ix],z[f"xyz_int_{f}"].reshape(-1,3)[pix[ix]]):raise ValueError("source parity")
    train=((pix//W+pix%W)%4)!=0
    a.out.mkdir(exist_ok=False)
    r={"scope":"Bounded exact nonlinear correction to original affine; internal development interpolation, no target180 or ray query; not physical qualification.","input_sha256":hashes,"correction_limit_mm":LIMIT/100,"scales":{}}
    for cell in (800,1600):
        k=str(cell//100)
        r["scales"][k]=run(P,N,handles,view,train,cell,getattr(a,"charts"+k),getattr(a,"splines"+k),getattr(a,"diagnostics"+k),a.out)
        print("Guarded scale complete:",k,flush=True)
    r["step21d_diagnostic_array_parity"]=True
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(r,f,indent=2)
    print(json.dumps(r,indent=2))
if __name__=="__main__":main()
