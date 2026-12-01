"""Finite classification controls; no private data read."""
import numpy as np
from consistency_ablation import classify_neighborhood
depths=np.ones((7,9))
depths[4,0]=1.02
depths[5,0]=np.nan
z=np.array([1.,.99,1.01,1.,.99,.99,-1.])
d=np.array([0.,0.,0.,.01,0.,0.,0.])
assert classify_neighborhood(z,depths,d).tolist()==[1,2,3,0,0,0,0]
print("Step12 consistency controls passed (not physical qualification).")
