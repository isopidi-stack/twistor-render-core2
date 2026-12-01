from fractions import Fraction as F
import numpy as np
from adaptive_reclip import radius,subclip,intersection,reasons
from band_holdout import hit_pair
n=(0,0,1)
assert radius(n,-5,5)==200
assert radius(n,-5,6)==150
assert radius(n,-12,13)==150
assert radius(n,-13,13)==100
assert radius((0,0,7),-35,35)==200
assert radius((0,0,-7),-91,91)==100
p=(6000,0,10000);O=(0,0,10000);V=(1,0,0)
B,Z=hit_pair(O,1,V,1,p,n,-50,50)
assert B==Z==(F(5800),F(6200))
assert subclip(B,O,1,V,1,p,n,200)==B
assert subclip(B,O,1,V,1,p,n,150)==(F(5850),F(6150))
assert subclip(B,O,1,V,1,p,n,100)==(F(5900),F(6100))
O=(0,175,10000)
B,Z=hit_pair(O,1,V,1,p,n,-50,50)
assert B is not None and subclip(B,O,1,V,1,p,n,150) is None
assert intersection((F(1),F(2)),(F(2),F(3)))==(F(2),F(2))
assert intersection((F(1),F(2)),(F(3),F(4))) is None
C=np.array([[.1,.1,.1],[.9,.9,.9]])
assert reasons([],C)==0
assert reasons([((F(10000),F(10100)),0)],C)==1
assert reasons([((F(10000),F(10500)),0)],C)==2
assert reasons([((F(10000),F(10100)),0),((F(10010),F(10100)),1)],C)==3
assert reasons([((F(10000),F(10500)),0),((F(10010),F(10100)),1)],C)==4
print("Step19 adaptive subset and gate-reason controls passed (not physical qualification).")
