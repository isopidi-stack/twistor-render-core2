from fractions import Fraction as F
from spline_charts import features,spline_fit,spline_res,sse_le,linear_solve
from affine_charts import fit
assert linear_solve([[2,1],[1,2]],[1,0])==[F(2,3),F(-1,3)]
assert linear_solve([[1,2],[2,4]],[1,2]) is None
rows=[(u,v,2*u-3*v+7+4*max(0,u-4)-5*max(0,v-4)) for u in range(9) for v in range(9)]
a=fit(rows)[1];m,full=spline_fit(rows,4,a)
assert full and m==(2,-3,7,4,-5,1)
assert all(spline_res(m,*p,4)==0 for p in rows)
rows=[(u,v,2*u+v+3) for u in range(4) for v in range(4)]
a=fit(rows)[1];m,full=spline_fit(rows,4,a)
assert not full and m==(*a[:3],0,0,a[3])
assert all(spline_res(m,*p,4)==0 for p in rows)
rows=[(u,v,(u*u+3*v*v+u*v)//5) for u in range(9) for v in range(9)]
a=fit(rows)[1];m,full=spline_fit(rows,4,a)
rr=[spline_res(m,*p,4) for p in rows]
from affine_charts import residual
assert full and sse_le(rr,m[-1],[residual(a,*p) for p in rows],a[-1])
for j in range(5):assert sum(features(u,v,4)[j]*r for (u,v,h),r in zip(rows,rr))==0
for (u,v,h),r in zip(rows,rr):assert F(sum(x*y for x,y in zip(m[:-1],features(u,v,4)))+r,m[-1])==h
print("Step21D exact additive spline controls passed (represented model only).")
