import numpy as np
from color_controls import color_controls,color_scores
c=np.array([[0.,0.,0.],[0.,0.,0.],[1.,1.,1.]])
cs,v,d=color_controls(c,np.array([0,0,60]),60)
assert np.allclose(cs[0],1/3) and np.allclose(cs[1],.5) and np.allclose(cs[2],1)
assert np.allclose(v,[2,0,2]) and d==(1.,0.,0.,2,3)
cs,v,d=color_controls(c,np.array([0,0,0]),0)
assert np.allclose(cs[0],cs[1]) and np.allclose(cs[0],cs[2])
assert np.allclose(v,[2,2,0]) and d==(1.,1.,1.,1,3)
try:color_controls(c,np.array([0,0,60]),120)
except ValueError:pass
else:raise AssertionError("undefined view accepted")
assert color_scores(np.array([[0.,0.,0.],[1.,1.,1.]]),np.zeros((2,3)),np.array([True,False]))=={"count":1,"rgb_mae":0.,"rgb_mse":0.,"rgb_psnr_db":None}
print("Step21A color controls passed (diagnostic only).")
