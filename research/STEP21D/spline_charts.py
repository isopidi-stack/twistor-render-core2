"""Step21D: exact rational additive spline extension of serialized affine charts.
Training-only feasibility, same Step21B fit/validation split and support. No ray query.
"""
import argparse,gzip,json,sys
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP21B"))
from affine_charts import sha,fit,residual,axis_order,groups,local_rows,footprint,supported,scores,D,W,H,FRAMES

EXPECTED={"step6":"be9420d0ae3b87c7638f4f8e766013437cd2e39972551b72b912d5748735e571",
 "patches":"213d9209c1305c6b5e480b1f63f7e5e23f7480657891bb1f1c1c3e692266ec36",
 "charts8":"5323a410032cfa1bb1c48aeb5f8ba415e04f6f2b284c4170588b20d185dfb919",
 "charts16":"2606f9484fef2ca958be8f8301cd234affda9f975e987f0b7d872e66aa81bd9b"}
COUNTS={800:(16344,741860,246550,246457),1600:(9560,912535,303894,292499)}
def features(u,v,k):
    return (u,v,1,max(0,u-k),max(0,v-k))

def linear_solve(G,y):
    """Exact square elimination; singular matrix returns None."""
    n=len(y);a=[[F(x) for x in r]+[F(b)] for r,b in zip(G,y)]
    for j in range(n):
        p=next((i for i in range(j,n) if a[i][j]),None)
        if p is None:return None
        a[j],a[p]=a[p],a[j];q=a[j][j]
        a[j]=[x/q for x in a[j]]
        for i in range(n):
            if i==j:continue
            q=a[i][j]
            if q:a[i]=[x-q*z for x,z in zip(a[i],a[j])]
    return [r[-1] for r in a]

def spline_fit(rows,k,affine):
    """Fixed midpoint hinges. Rank failure falls back to the exact affine baseline."""
    G=[[0]*5 for _ in range(5)];y=[0]*5
    for u,v,h in rows:
        f=features(u,v,k)
        for i,x in enumerate(f):
            y[i]+=x*h
            for j in range(i,5):G[i][j]+=x*f[j]
    for i in range(5):
        for j in range(i):G[i][j]=G[j][i]
    q=linear_solve(G,y)
    if q is None:
        a,b,c,d=affine
        return (a,b,c,0,0,d),False
    den=lcm(*(x.denominator for x in q))
    return tuple(int(x*den) for x in q)+(den,),True

def spline_res(m,u,v,h,k):
    return m[-1]*h-sum(a*b for a,b in zip(m[:-1],features(u,v,k)))

def sse_le(a,ad,b,bd):
    return sum(x*x for x in a)*bd*bd <= sum(x*x for x in b)*ad*ad

def run_scale(P,N,handles,view,train,cell,path,out):
    k=cell//2;models={};seen=np.zeros(len(P),bool);active=np.zeros(len(P),bool)
    te=np.full((2,len(P)),np.nan);ve=np.full_like(te,np.nan)
    mapped=np.zeros(len(P),bool);covered=np.zeros(len(P),bool)
    inside=np.zeros((2,len(P)),bool);validation_active=np.zeros(len(P),bool)
    nfull=0;nonlinear=0;improved=0;fallback=0
    dest=out/("splines_"+str(cell//100)+"mm.jsonl.gz")
    with gzip.open(path,"rt",encoding="ascii") as src,gzip.open(dest,"xt",encoding="ascii") as dst:
        for line in src:
            r=json.loads(line);key=tuple(r["key"]);axes=tuple(r["axes"])
            if key in models or len(key)!=4 or not 0<=key[0]<len(FRAMES) or sorted(axes)!=[0,1,2]:raise ValueError("chart key")
            ids=np.asarray([x[0] for x in r["samples"]],np.int64);ix=np.searchsorted(handles,ids)
            if np.any(ix>=len(handles)) or not np.array_equal(handles[ix],ids) or len(np.unique(ix))!=len(ix) or np.any(seen[ix]):raise ValueError("handle")
            if len(ix)<16 or not np.all(train[ix]) or np.any(view[ix]!=key[0]) or np.any(P[ix]//cell!=np.array(key[1:])) or axis_order(N[ix])!=axes:raise ValueError("chart identity")
            rows=local_rows(P,ix,key,axes,cell);old=fit(rows)
            if old is None or tuple(tuple(x) for x in r["coefficients"])!=old:raise ValueError("affine fit parity")
            rr=[[residual(m,*p) for p in rows] for m in old]
            if [[int(handles[i]),u,v,rc,ra] for i,(u,v,h),rc,ra in zip(ix,rows,*rr)]!=r["samples"] or [[min(x),max(x)] for x in rr]!=r["residual_extrema"]:raise ValueError("source replay parity")
            affine=old[1];m,full=spline_fit(rows,k,affine);sr=[spline_res(m,*p,k) for p in rows]
            if not sse_le(sr,m[-1],rr[1],affine[-1]):raise AssertionError("nested least squares SSE")
            # Every affine basis column remains a normal equation, plus hinges for full rank.
            for j in range(5 if full else 3):
                if sum(features(u,v,k)[j]*z for (u,v,h),z in zip(rows,sr)):raise AssertionError("normal equation")
            nfull+=full;fallback+=not full;nonlinear+=bool(m[3] or m[4])
            improved+=not sse_le(rr[1],affine[-1],sr,m[-1])
            seen[ix]=True;active[ix]=full
            te[0,ix]=[float(F(x,affine[-1])) for x in rr[1]]
            te[1,ix]=[float(F(x,m[-1])) for x in sr]
            models[key]=(axes,affine,tuple(r["residual_extrema"][1]),ix)
            dst.write(json.dumps({"key":key,"axes":axes,"knot":k,"full_rank":full,"coefficients":m,
              "residual_extrema":[min(sr),max(sr)],"samples":[[int(handles[i]),u,v,z] for i,(u,v,h),z in zip(ix,rows,sr)]},separators=(",",":"))+"\n")
    if (len(models),int(seen.sum()))!=COUNTS[cell][:2]:raise ValueError("fit count")
    digest=sha(dest);replayed=np.zeros(len(P),bool);new={}
    # Re-open closed serialized authority and independently reconstruct fitted XYZ.
    with gzip.open(dest,"rt",encoding="ascii") as f:
        for line in f:
            r=json.loads(line);key=tuple(r["key"]);axes,a,ae,ix=models[key];m=r["coefficients"];rows=r["samples"]
            if key in new or tuple(r["axes"])!=axes or r["knot"]!=k or len(m)!=6 or m[-1]<=0 or len(rows)!=len(ix) or np.any(replayed[ix]):raise ValueError("replay record")
            if not np.array_equal(active[ix],np.full(len(ix),r["full_rank"],bool)):raise ValueError("rank parity")
            if [min(x[3] for x in rows),max(x[3] for x in rows)]!=r["residual_extrema"]:raise ValueError("extrema")
            actual=local_rows(P,ix,key,axes,cell)
            for i,(hid,u,v,z),p in zip(ix,rows,actual):
                h,rem=divmod(sum(a*b for a,b in zip(m[:-1],features(u,v,k)))+z,m[-1])
                if rem or hid!=int(handles[i]) or (u,v,h)!=p:raise ValueError("exact spline replay")
            replayed[ix]=True;new[key]=(m,r["residual_extrema"],r["full_rank"])
    if not np.array_equal(seen,replayed) or len(new)!=len(models):raise ValueError("replay count")
    # Internal validation coordinates read only for diagnostic evaluation, not fitting.
    for key,ix in groups(P,view,np.flatnonzero(~train),cell):
        if key not in models:continue
        axes,a,ae,fi=models[key];m,me,full=new[key]
        rows=local_rows(P,ix,key,axes,cell)
        grid=footprint([p[:2] for p in local_rows(P,fi,key,axes,cell)])
        mapped[ix]=True;covered[ix]=[supported(u,v,grid) for u,v,h in rows];validation_active[ix]=full
        for j,rr,den,ext in ((0,[residual(a,*p) for p in rows],a[-1],ae),(1,[spline_res(m,*p,k) for p in rows],m[-1],me)):
            ve[j,ix]=[float(F(x,den)) for x in rr]
            inside[j,ix]=[ext[0]<=x<=ext[1] for x in rr]
    if (int(mapped.sum()),int(covered.sum()))!=COUNTS[cell][2:]:raise ValueError("support parity")
    report={"charts":len(models),"full_rank_charts":nfull,"affine_fallback_charts":fallback,
            "nonzero_hinge_charts":nonlinear,"strict_training_sse_improvement_charts":improved,
            "exact_training_replay_samples":int(replayed.sum()),"full_rank_training_samples":int(active.sum()),
            "validation_chart_mapped":int(mapped.sum()),"validation_supported":int(covered.sum()),
            "full_rank_validation_supported":int((covered&validation_active).sum()),
            "model_sha256":digest,"model_bytes":dest.stat().st_size,"models":{}}
    for j,name in enumerate(("affine","spline")):
        report["models"][name]={"train":scores(te[j],seen),"validation_mapped":scores(ve[j],mapped),
           "validation_supported":scores(ve[j],covered),"validation_full_rank_supported":scores(ve[j],covered&validation_active),
           "validation_supported_inside_train_extrema":int((inside[j]&covered).sum())}
    p=out/("spline_diagnostics_"+str(cell//100)+"mm.npz")
    with p.open("xb") as f:np.savez_compressed(f,source_flat_index=handles,fit_split=train,fit_eligible=seen,
        fit_full_rank=active,validation_mapped=mapped,validation_supported=covered,validation_full_rank=validation_active,
        validation_height_residual_units=ve,validation_inside_train_extrema=inside)
    report["diagnostics_sha256"]=sha(p)
    return report

def main():
    ap=argparse.ArgumentParser()
    for k in (*EXPECTED,"out"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    hashes={k:sha(getattr(a,k)) for k in EXPECTED}
    if hashes!=EXPECTED:raise ValueError("input identities")
    with np.load(a.patches,allow_pickle=False) as z:
        if z["frame_ids"].tolist()!=list(FRAMES):raise ValueError("source frames")
        handles=z["source_flat_index"];P=z["centers"];N=z["normals"]
    if handles.shape!=(1280040,) or P.shape!=(len(handles),3) or N.shape!=P.shape or not all(np.issubdtype(x.dtype,np.signedinteger) for x in (handles,P,N)):raise ValueError("shape/type")
    if np.any(handles[1:]<=handles[:-1]) or np.any(handles<0) or np.any(handles>=len(FRAMES)*W*H) or np.any(P<-1000000) or np.any(P>1000000) or np.any(np.all(N==0,axis=1)):raise ValueError("source")
    view=handles//(W*H);pix=handles%(W*H)
    with np.load(a.step6,allow_pickle=False) as z:
        for j,f in enumerate(FRAMES):
            ix=np.flatnonzero(view==j)
            if not np.array_equal(P[ix],z[f"xyz_int_{f}"].reshape(-1,3)[pix[ix]]):raise ValueError("source center parity")
    train=((pix//W+pix%W)%4)!=0
    a.out.mkdir(exist_ok=False)
    report={"scope":"Exact additive piecewise-affine spline extension, fixed training midpoint knots, conditional internal interpolation only; no target180 data, ray rendering or physical qualification.",
       "input_sha256":hashes,"source_frames":FRAMES,"source_centers":len(P),"fit_samples":int(train.sum()),"validation_samples":int((~train).sum()),"scales":{}}
    for cell,path in ((800,a.charts8),(1600,a.charts16)):
        report["scales"][str(cell//100)]=run_scale(P,N,handles,view,train,cell,path,a.out)
        print("Spline scale complete:",cell//100,flush=True)
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
