"""Finite controls for Step11 workstation scripts; no capture access."""
import numpy as np
from audit_atlas import interp, kan, rotation_replay, F
from ray_support_holdout import make_index,proxy_query
assert interp(F(1,4),[F(0),F(1)],[F(0),F(8)])==2
assert interp(F(-1),[F(0),F(1)],[F(3),F(8)])==3
wi=np.zeros((3,2,5),dtype=np.int16)
wo=np.full((3,5),512,dtype=np.int16)
assert kan(1,2,np.array([3,4,10],dtype=np.float32),wi,wo)==30
assert np.array_equal(rotation_replay(np.array([[3,4]]),np.array([5]),np.array([[1,0,-1]]),np.array([10,20,30]),np.eye(3,dtype=np.float32)),[[14,24,34]])
# Stored dyadic matrix interpreted exactly; not asserted orthogonal.
assert np.array_equal(rotation_replay(np.array([[1,3]]),np.array([0]),np.zeros((1,3),dtype=int),np.zeros(3,dtype=int),np.diag([.5,.5,1]).astype(np.float32)),[[0,2,0]])
def query(points,colors,views,cap=4096):
    p=np.array(points,dtype=float); r=.001
    return proxy_query(p,np.array(colors,dtype=float),np.array(views),np.array([[0.,0.,-1.]]),np.array([1.]),make_index(p,r),r,cap)
s,d,c,b=query([[0,0,-1],[0,0,-2]],[[1,0,0],[0,1,0]],[0,1])
assert s[0]==2 and abs(d[0]-1)<1e-12 and np.array_equal(c[0],[1,0,0])
s,d,c,b=query([[0,0,-1],[0,0,-1]],[[1,0,0],[1,0,0]],[0,1])
assert s[0]==3
s,d,c,b=query([[0,0,-1],[0,0,-1]],[[1,0,0],[0,1,0]],[0,1])
assert s[0]==1 and np.isnan(d[0])
s,d,c,b=query([[0,0,-1],[0,0,-1]],[[1,0,0],[1,0,0]],[0,1],1)
assert s[0]==4
s,d,c,b=query([[.01,0,-1]],[[1,0,0]],[0])
assert s[0]==0
print("STEP11 synthetic controls passed (not sensor or physical qualification).")
