"""Step21A: matched color controls on the original Step17 geometry.
No new intersections, fit, or search. Diagnostic ungated predictions are not accepted colors.
"""
import argparse, gzip, json, sys, zipfile
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"STEP20"))
from directional_replay import EXPECTED as OLD_EXPECTED,NAMES,EXPECTED_STATS,read_hits,training,empty,observe,reasons,nearest_view
from band_holdout import D,W,H,NEAR,TARGET,FRAMES,FRONT,WIDTH,sha,camera,exact_camera,exact_ray,metrics,display

EXPECTED={**OLD_EXPECTED,
    "zero_directional":"c467968f62df48f5676dc45e593c661815eac7961efee1cd751b426e11f703f5",
    "band_directional":"a7550142e58f8876ab7efef3bcea23d0aaa18f29f14bc2647ea5cbfb98f088ec"}
POLICIES=("pooled_ungated","balanced_ungated","nearest_ungated")
FIELDS=("state","axial_depth","rgb","proxy_bounds","geometry_depth","geometry_valid",
        "color_valid","selected_color_view","selected_color_count","baseline_gate_reason")

def spread(c):
    return float(np.max(c.max(axis=0)-c.min(axis=0)))

def color_controls(c,views,selected):
    """Same samples; sample-weighted mean, equal-view mean, selected-view mean.
    Variance decomposition is observational, not a material or directional causality test.
    """
    fs=np.unique(views)
    if not len(fs) or selected not in fs:raise ValueError("selected view")
    groups=[c[views==f] for f in fs]
    means=np.array([g.mean(axis=0) for g in groups])
    pooled=c.mean(axis=0);balanced=means.mean(axis=0);nearest=c[views==selected].mean(axis=0)
    total=float(np.sum((c-pooled)**2))
    within=sum(float(np.sum((g-m)**2)) for g,m in zip(groups,means))
    between=sum(len(g)*float(np.sum((m-pooled)**2)) for g,m in zip(groups,means))
    if not np.isclose(total,within+between,rtol=1e-10,atol=1e-12):raise ValueError("variance decomposition")
    return (pooled,balanced,nearest),(total,within,between),(
        spread(c),max(spread(g) for g in groups),spread(c[views==selected]),len(fs),len(c))

def color_scores(rgb,gt,mask):
    m=mask&np.all(np.isfinite(rgb),axis=1)
    out={"count":int(m.sum())}
    if np.any(m):
        e=rgb[m]-gt[m];mse=float(np.mean(e*e))
        out.update(rgb_mae=float(np.mean(np.abs(e))),rgb_mse=mse,
                   rgb_psnr_db=float(-10*np.log10(mse)) if mse else None)
    return out

def equal(x,y):
    return x.dtype==y.dtype and np.array_equal(x,y,equal_nan=True)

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
    pixels=(np.arange(0,H,4)[:,None]*W+np.arange(0,W,4)[None,:]).ravel();n=len(pixels)
    old={};directional={}
    for k,field in zip(NAMES,("zero_directional","band_directional")):
        with np.load(getattr(a,k),allow_pickle=False) as z:
            if not np.array_equal(z["pixels"],pixels):raise ValueError("old pixels")
            old[k]=tuple(z[x] for x in FIELDS[:4])
        with np.load(getattr(a,field),allow_pickle=False) as z:
            if not np.array_equal(z["pixels"],pixels):raise ValueError("directional pixels")
            directional[k]={x:z[x] for x in FIELDS}
    replay={k:empty(n) for k in NAMES};new={k:empty(n) for k in NAMES}
    geom={k:np.full(n,np.nan) for k in NAMES}
    choice={k:np.full(n,-1,np.int16) for k in NAMES}
    count={k:np.zeros(n,np.int32) for k in NAMES}
    gate={k:np.zeros(n,np.uint8) for k in NAMES}
    colors={k:{p:np.full((n,3),np.nan) for p in POLICIES} for k in NAMES}
    var={k:np.full((n,3),np.nan) for k in NAMES}
    diag={k:np.full((n,5),np.nan) for k in NAMES}
    stats={k:{x:0 for x in EXPECTED_STATS[k]} for k in NAMES}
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
                pred,g,j,cnt=observe(hs[k],C,views,V,M,O,L,origins)
                for dst,src in ((replay[k],base),(new[k],pred)):
                    for field,val in zip(dst,src):field[i]=val
                geom[k][i]=g;choice[k][i]=j;count[k][i]=cnt;gate[k][i]=reasons(hs[k],C)
                if not np.isfinite(g):continue
                if j<0:raise ValueError("undefined selected view on width-pass ray")
                near=min(I[0] for I,q in hs[k])
                ix=np.asarray([q for I,q in hs[k] if I[0]<=near+FRONT],dtype=np.int64)
                cs,vv,dd=color_controls(C[ix],views[ix],j)
                for p,val in zip(POLICIES,cs):colors[k][p][i]=val
                var[k][i]=vv;diag[k][i]=dd
            if i%2048==0:print("Color control replay:",i,"/",n,flush=True)
        if f.readline():raise ValueError("extra history")
    if stats!=EXPECTED_STATS:raise ValueError("interval stats")
    for k in NAMES:
        if any(not equal(x,y) for x,y in zip(replay[k],old[k])):raise ValueError("Step17 parity "+k)
        s,d,c,bb=new[k]
        produced=(s,d,c,bb,geom[k],np.isfinite(geom[k]),np.isin(s,[2,3]),choice[k],count[k],gate[k])
        for name,x in zip(FIELDS,produced):
            if not equal(x,directional[k][name]):raise ValueError("Step20 parity "+k+" "+name)
        g=np.isfinite(geom[k]);ad=np.isin(s,[2,3]);basead=np.isin(replay[k][0],[2,3])
        if np.any(basead&~ad) or np.any(ad&~g):raise ValueError("admission")
        for p in POLICIES:
            if not np.array_equal(np.all(np.isfinite(colors[k][p]),axis=1),g):raise ValueError("matched geometry")
        if not np.array_equal(colors[k]["nearest_ungated"][ad],c[ad]):raise ValueError("nearest parity")
        if not np.array_equal(colors[k]["pooled_ungated"][basead],replay[k][2][basead]):raise ValueError("pooled parity")
    a.out.mkdir(exist_ok=False)
    pred_sha={}
    for k in NAMES:
        path=a.out/(k+"_color_controls.npz")
        with path.open("xb") as f:np.savez_compressed(f,pixels=pixels,geometry_depth=geom[k],geometry_valid=np.isfinite(geom[k]),selected_color_view=choice[k],baseline_admitted=np.isin(replay[k][0],[2,3]),directional_admitted=np.isin(new[k][0],[2,3]),variance_sums=var[k],diagnostics=diag[k],**colors[k])
        pred_sha[k]=sha(path)
    # No target measurements accessed until predictions written and replay parity checked.
    with np.load(a.step6,allow_pickle=False) as z:
        gt=z[f"xyz_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        c=z[f"rgb_int_{TARGET}"].reshape(-1,3)[pixels].astype(float)/D
        crop=z[f"shoe_mask_{TARGET}"].reshape(-1)[pixels].astype(bool)
    zgt=-((gt-b)@R)[:,2];valid=crop&(zgt>NEAR)&np.all(np.isfinite(c),axis=1)
    report={"scope":"Fixed Step17 geometry and Step20 view selection, diagnostic ungated color controls only; no physical color/visibility qualification, no new capture.",
      "target":TARGET,"queries":n,"input_sha256":hashes,"prediction_sha256":pred_sha,"step17_array_parity":True,"step20_all_ten_fields_parity":True,"interval_parity":True,
      "diagnostic_columns":["pooled_range","max_within_view_range","selected_view_range","geometric_view_count","sample_count"],
      "variance_columns":["total_ss","within_view_ss","between_view_ss"],"variants":{}}
    for k in NAMES:
        g=np.isfinite(geom[k]);a0=np.isin(replay[k][0],[2,3]);a1=np.isin(new[k][0],[2,3])
        cohorts={"all_width_pass":valid&g,"originally_admitted":valid&a0,"newly_admitted":valid&~a0&a1,"still_color_rejected":valid&g&~a1}
        out={"cohorts":{}}
        for label,m in cohorts.items():
            s=var[k][m].sum(axis=0);d=diag[k][m]
            out["cohorts"][label]={"count":int(m.sum()),"color_scores":{p:color_scores(colors[k][p],c,m) for p in POLICIES},
              "variance_sums":dict(zip(("total","within_view","between_view"),map(float,s))),
              "between_view_fraction":float(s[2]/s[0]) if s[0]>0 else None,
              "pooled_range_over_gate":int(np.sum(d[:,0]>.1)),"any_within_view_range_over_gate":int(np.sum(d[:,1]>.1)),
              "selected_view_range_over_gate":int(np.sum(d[:,2]>.1))}
        report["variants"][k]=out
    with (a.out/"report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2)
    print(json.dumps(report,indent=2))
if __name__=="__main__":main()
