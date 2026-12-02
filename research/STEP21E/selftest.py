from fractions import Fraction as F
from guarded_splines import guarded,bound,val,lift
from spline_charts import spline_fit,spline_res,sse_le
from affine_charts import fit,residual
a=(0,0,0,1);m=(0,0,0,10,-3,1)
g,l,b=guarded(a,m,800)
assert b==4000 and l==F(1,80) and bound(a,g,800)==50
for u in range(0,801,17):
    for v in range(0,801,19):
        assert abs(val(g,u,v,400)-val(lift(a),u,v,400))<=50
assert guarded(a,lift(a),800)==(lift(a),F(1),F(0))
assert guarded(a,m,800,0)[0]==lift(a)
rows=[(u,v,2*u-v+7+10*max(0,u-400)) for u in range(0,801,100) for v in range(0,801,100)]
a=fit(rows)[1];m,rank=spline_fit(rows,400,a)
assert rank
g,l,b=guarded(a,m,800)
ra=[residual(a,*p) for p in rows];rm=[spline_res(m,*p,400) for p in rows];rg=[spline_res(g,*p,400) for p in rows]
assert sse_le(rm,m[-1],rg,g[-1]) and sse_le(rg,g[-1],ra,a[-1])
for (u,v,h),r in zip(rows,rg):assert val(g,u,v,400)+F(r,g[-1])==h
print("Step21E exact bounded correction controls passed (not physical qualification).")
