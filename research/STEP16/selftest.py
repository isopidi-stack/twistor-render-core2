"""Step16 finite mathematical and fitting controls."""
from fractions import Fraction as F
import numpy as np
from planar_holdout import disk_hit,fit_disks,exact_camera,exact_ray,W,H
p=(0,0,10000);n=(0,0,1)
assert disk_hit((0,0,0),1,(0,0,1),1,p,n)==10000
assert disk_hit((200,0,0),1,(0,0,1),1,p,n)==10000
assert disk_hit((201,0,0),1,(0,0,1),1,p,n) is None
assert disk_hit((0,0,0),1,(0,0,-1),1,p,n) is None
assert disk_hit((0,0,10000),1,(1,0,0),1,(6000,0,10000),n)=="coplanar"
assert disk_hit((0,201,10000),1,(1,0,0),1,(6000,0,10000),n) is None
assert disk_hit((0,0,0),1,(1,0,0),1,p,n) is None
assert disk_hit((1,2,3),2,(0,0,3),2,p,n)==F(19997,3)
assert disk_hit((0,0,0),1,(0,0,1),1,(0,0,4999),n) is None
meta={"poses":[[1.,2.,3.,4.,0.,0.,0.]],"perFrameIntrinsicCoeffs":[[600.,600.,360.,480.]]}
R,(O,L),K=exact_camera(meta,0)
assert all(sum(R[i][k]*R[j][k] for k in range(3))==int(i==j) for i in range(3) for j in range(3))
v,m=exact_ray(R,K,320*W+240)
assert all(F(v[i],m)==-R[i][2] for i in range(3))
Y,X=np.indices((H,W),dtype=np.int64)
P=np.stack((X*50,Y*50,np.full_like(X,10000)),axis=2).reshape(-1,3)
good=np.ones(W*H,bool)
mask,N=fit_disks(P,good)
assert int(mask.sum())==(H-2)*(W-2)
assert np.all(N[mask]==[0,0,10000])
good[100*W+100]=False
m,_=fit_disks(P,good)
assert int(mask.sum()-m.sum())==9
print("Step16 controls passed (finite model controls, not physical qualification).")
