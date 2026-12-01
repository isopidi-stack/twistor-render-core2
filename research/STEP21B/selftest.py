import numpy as np
from fractions import Fraction as F
from affine_charts import fit,residual,footprint,supported,axis_order,local_rows
rows=[(u,v,2*u-3*v+7) for u in range(4) for v in range(4)]
c,a=fit(rows)
assert a==(2,-3,7,1)
assert all(residual(a,*p)==0 for p in rows)
assert sum(residual(c,*p) for p in rows)==0
rows=[(u,v,(u+v)//2) for u in range(0,8,2) for v in range(0,8,2)]
c,a=fit(rows)
assert a==(1,1,0,2)
assert fit([(i,i,i) for i in range(16)]) is None
assert fit([(1,1,2)]*16) is None
g=footprint([(-200,0),(200,0)])
assert supported(0,200,g) and not supported(0,201,g)
assert supported(-400,-200,g) and not supported(-401,0,g)
assert axis_order(np.array([[1,-10,0],[-1,10,0]]))==(0,2,1)
assert local_rows(np.array([[-1,-800,1]]),np.array([0]),(0,-1,-1,0),(0,1,2),800)==[(799,0,1)]
# Independent direct normal equations and exact rational coefficient recovery.
rng=np.random.default_rng(21)
for _ in range(100):
    rows=[tuple(map(int,p)) for p in rng.integers(-20,21,size=(32,3))]
    c,a=fit(rows)
    for m in (c,a):
        rr=[residual(m,*p) for p in rows]
        assert sum(rr)==0
        if m==a:
            assert sum(p[0]*r for p,r in zip(rows,rr))==sum(p[1]*r for p,r in zip(rows,rr))==0
        for (u,v,h),r in zip(rows,rr):
            assert F(m[0]*u+m[1]*v+m[2]+r,m[3])==h
print("Step21B affine chart controls passed (represented arithmetic only).")
