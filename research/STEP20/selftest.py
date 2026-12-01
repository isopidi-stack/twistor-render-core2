from fractions import Fraction as F
import numpy as np
from directional_replay import angle_key,nearest_view,observe
assert angle_key((0,0,1),(0,0,2))>angle_key((0,0,1),(1,0,2))
assert angle_key((0,0,1),(1,0,0))>angle_key((0,0,1),(0,0,-2))
assert angle_key((0,0,1),(1,0,-2))>angle_key((0,0,1),(0,0,-2))
assert angle_key((0,0,1),(0,0,2))==angle_key((0,0,1),(0,0,3))
V=(0,0,1);O=(0,0,0);origins={0:((0,0,0),1),60:((10000,0,0),1)}
assert nearest_view(V,1,O,1,F(10000),origins,[60,0])==0
assert nearest_view(V,1,O,1,F(10000),{0:origins[0],60:origins[0]},[60,0])==0
C=np.array([[.1,.1,.1],[.9,.9,.9]])
views=np.array([0,60])
hits=[((F(10000),F(10000)),0),((F(10100),F(10100)),1)]
pred,g,j,n=observe(hits,C,views,V,1,O,1,origins)
assert pred[0]==3 and g==pred[1] and j==0 and n==1 and np.array_equal(pred[2],C[0])
pred,g,j,n=observe(hits,C,np.array([0,0]),V,1,O,1,origins)
assert pred[0]==1 and np.isfinite(g)
pred,g,j,n=observe([((F(10000),F(10500)),0)],C,views,V,1,O,1,origins)
assert pred[0]==1 and np.isnan(g)
print("Step20 directional and fixed geometry controls passed (not physical qualification).")
