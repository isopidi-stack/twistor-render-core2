"""Exact interval and display controls, no capture access."""
from fractions import Fraction as F
import numpy as np
from band_holdout import hit_pair,clip,union,basis,dot,display
def hit(o,v,lo=-50,hi=50,p=(0,0,10000),n=(0,0,1),L=1,M=1):
    return hit_pair(o,L,v,M,p,n,lo,hi)
assert hit((0,0,0),(0,0,1))==((F(9950),F(10050)),(F(10000),F(10000)))
assert hit((200,200,0),(0,0,1))[0] is not None
assert hit((201,0,0),(0,0,1))==(None,None)
assert hit((0,0,10000),(1,0,0),p=(6000,0,10000))==((F(5800),F(6200)),(F(5800),F(6200)))
assert hit((0,0,10020),(1,0,0),p=(6000,0,10000))==((F(5800),F(6200)),None)
assert hit((0,0,10100),(1,0,0),p=(6000,0,10000))==(None,None)
assert hit((0,0,0),(0,0,-1))==(None,None)
assert hit((0,0,0),(0,0,2),p=(0,0,20000),n=(0,0,4),lo=-200,hi=200)==((F(9975),F(10025)),(F(10000),F(10000)))
assert clip((F(0),F(5)),0,1,0,2)==(F(0),F(5))
assert clip((F(0),F(5)),0,3,0,2) is None
assert union([(F(0),F(1)),(F(1),F(2)),(F(4),F(5))])==[(F(0),F(2)),(F(4),F(5))]
for n in ((1,2,3),(0,0,1),(1,1,0),(1,-5,7)):
    u,v,hu,hv=basis(n)
    assert dot(n,u)==dot(n,v)==dot(u,v)==0
    assert hu*hu<=200**2*dot(u,u) and hv*hv<=200**2*dot(v,v)
C=np.array([[.2,.2,.2],[.2,.2,.2]])
views=np.array([0,60])
assert display([((F(10000),F(10100)),0),((F(10050),F(10200)),1)],C,views)[0]==3
assert display([((F(10000),F(10500)),0)],C,views)[0]==1
print("Step17 exact band controls passed (not physical qualification).")
