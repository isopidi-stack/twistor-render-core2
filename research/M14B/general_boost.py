import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json
from pathlib import Path
from extended import cam,boost,transform
from render import encode,decode,spinor,herm
from lorentz import projerr,relative
R=Path(__file__).resolve().parent
n=np.array([1.,2.,3.]);n/=np.linalg.norm(n);rows=[]
for size in [32,384]:
 o,_,d,_=cam(7,48,size);z=encode(o,spinor(d));along=d@n;perp=d-along[:,None]*n
 for eta in [.01,.5,2.,5.,10.]:
  A,B=boost(n,eta);Ai,Bi=boost(n,-eta);zt=transform(z,A,B);back=transform(zt,Ai,Bi);dr=decode(zt)[0];pp=np.exp(-eta)*(1+along);mm=np.exp(eta)*(1-along);T=(pp+mm)/2;ref=perp/T[:,None]+((pp-mm)/(pp+mm))[:,None]*n;X=A@herm(o)@A.conj().T;inc=relative(zt[:,:2],1j*(zt[:,2:]@X.T));rows.append(dict(size=size,eta=eta,roundtrip_projective=projerr(back,z),aberration=float(np.max(abs(dr-ref))),incidence_relative=inc,det_error=float(abs(np.linalg.det(A)-1))))
(R/'general_boost_results.json').write_text(json.dumps(rows,indent=2)+'\n')
print(rows[-1])
