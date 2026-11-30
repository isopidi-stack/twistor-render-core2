"""M8: continuous anisotropic Gaussian density, additive half-ray integral."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad
from PIL import Image
from time import perf_counter
from pathlib import Path
import json
ROOT=Path(__file__).parent
rng=np.random.default_rng(823)
# Two families of finite Gaussian filaments aligned to the axis-centered Robinson directions.
n=48
th=np.arange(n)*2*np.pi/n
r=np.where(np.arange(n)%2==0,.43,.66)
u=r*np.exp(1j*th)
# Same admissible spinor chart as M3.
zeta=u/(1j*(1+np.sqrt(1-r*r)))
p=np.stack([np.ones(n),zeta],axis=-1)
def direction(p):
 a,b=p[...,0],p[...,1]; N=abs(a)**2+abs(b)**2
 return np.stack([2*np.real(a.conj()*b),2*np.imag(a.conj()*b),abs(a)**2-abs(b)**2],axis=-1)/N[...,None]
def herm(x):
 a,b,c=np.moveaxis(x,-1,0); out=np.empty(x.shape[:-1]+(2,2),complex)
 out[...,0,0]=c;out[...,1,1]=-c;out[...,0,1]=a-1j*b;out[...,1,0]=a+1j*b
 return out
axes=direction(p); centers=np.stack([u.real,u.imag,.14*np.sin(3*th)],axis=-1)
width=.038; length=.62
Q=np.eye(3)[None,:,:]/width**2+(1/length**2-1/width**2)*axes[:,:,None]*axes[:,None,:]
colors=np.where((np.arange(n)%2==0)[:,None],np.array([.04,.85,1]),np.array([1,.53,.055])); weights=colors*.11
O=np.array([2.7,-3.5,2.0]); forward=-O/np.linalg.norm(O); right=np.cross(forward,[0,0,1]);right/=np.linalg.norm(right);up=np.cross(right,forward)
W=H=224; xx,yy=np.meshgrid(np.linspace(-.43,.43,W),np.linspace(.43,-.43,H)); d=forward+xx[...,None]*right+yy[...,None]*up;d/=np.linalg.norm(d,axis=-1,keepdims=True); d=d.reshape(-1,3)
# Two-chart spinor encoding, stable at both poles.
def spinor(d):
 x,y,z=d.T; P=np.empty((len(d),2),complex); m=z>=0
 P[m,0]=np.sqrt((1+z[m])/2);P[m,1]=(x[m]+1j*y[m])/(2*P[m,0]);P[~m,1]=np.sqrt((1-z[~m])/2);P[~m,0]=(x[~m]-1j*y[~m])/(2*P[~m,1]);return P
pi=spinor(d); omega=1j*np.einsum('ij,pj->pi',herm(O),pi); Z=np.concatenate([omega,pi],axis=1)
# decode ray direction from CP3 and recover perpendicular foot using incidence at t=0.
def decode(Z):
 om,pi=Z[:,:2],Z[:,2:]; dr=direction(pi)
 # solve antisymmetric incidence for real perpendicular foot: D=F dot x + c.
 a,b=pi.T; c=a*om[:,1]-b*om[:,0]; F=np.stack([-1j*(a*a-b*b),a*a+b*b,2j*a*b],axis=1)
 # real/imag rows orthogonal with squared norm N^2 (up to rounding).
 N=abs(a)**2+abs(b)**2
 foot=-(c.real[:,None]*F.real+c.imag[:,None]*F.imag)/N[:,None]**2
 return dr,foot
D,foot=decode(Z); expected=O-(D@O)[:,None]*D
# CP3 encodes an oriented null line, not ray start; retain longitudinal origin separately.
longitudinal=D@O; origins=foot+longitudinal[:,None]*D
# analytical formula, stable perpendicular residual via closest point in Q metric.
def analytic(D,origins):
 out=np.zeros((len(D),3))
 for c,q,w in zip(centers,Q,weights):
  delta=origins-c; dq=D@q; A=np.sum(dq*D,axis=1); B=np.sum(dq*delta,axis=1); t=-B/A
  closest=delta+t[:,None]*D; C=np.sum((closest@q)*closest,axis=1)
  val=np.sqrt(np.pi/(2*A))*np.exp(-C/2)*erfc(B/np.sqrt(2*A));out+=val[:,None]*w
 return out
# independent direct quadrature of original density, not completed square; split at closest points to avoid missed narrow peaks.
def numerical_ray(origin,dr):
 out=np.zeros(3);err=0.
 for c,q,w in zip(centers,Q,weights):
  delta=origin-c; A=dr@q@dr; peak=-(dr@q@delta)/A; sd=1/np.sqrt(A)
  cuts=sorted(set([0.,*([max(0.,peak+k*sd) for k in (-10,-4,0,4,10)])]))
  def f(t):
   v=origin+t*dr-c;return np.exp(-.5*(v@q@v))
  v=0.
  for lo,hi in zip(cuts,cuts[1:]+[np.inf]):
   a,e=quad(f,lo,hi,epsabs=2e-13,epsrel=2e-11);v+=a;err+=e*np.max(w)
  out+=v*w
 return out,err
analytic(D[:100],origins[:100]); times=[]
for _ in range(3):
 t=perf_counter(); I=analytic(D,origins);times.append(perf_counter()-t)
cart=analytic(d,np.broadcast_to(O,d.shape)); idx=np.unique(np.r_[rng.choice(len(D),80,replace=False),np.argsort(I.max(axis=1))[-16:]])
t=perf_counter(); nums=[numerical_ray(O,d[i]) for i in idx];qt=perf_counter()-t
ref=np.array([v for v,e in nums]); err=np.max(np.abs(ref-I[idx]));
# covariance checks with independent homogeneous scales, and translated geometry/camera incidence.
lam=np.exp(rng.uniform(-3,3,len(Z))+1j*rng.uniform(-np.pi,np.pi,len(Z)));ds,fs=decode(Z*lam[:,None]);
res=np.max(abs(omega-1j*np.einsum('pij,pj->pi',herm(O+2*D),pi)+2j*pi))
# Save images with common exposure, reference analytically integrated Cartesian camera.
def save(a,name):
 rgb=np.uint8(np.clip(1-np.exp(-a.reshape(H,W,3)*13),0,1)**.65*255+.5);Image.fromarray(rgb).save(ROOT/name);return rgb
rgb=save(I,'projective.png');rgb2=save(cart,'cartesian.png')
results=dict(sources=n,pixels=W*H,quadrature_pixels=len(idx),analytic_median_seconds=float(np.median(times)),quadrature_seconds=qt,quadrature_max_abs_error=float(err),quadrature_max_estimated_error=max(e for v,e in nums),cartesian_max_abs_error=float(np.max(abs(I-cart))),rgb_different=int(np.count_nonzero(rgb!=rgb2)),direction_error=float(np.max(abs(D-d))),foot_error=float(np.max(abs(foot-expected))),origin_error=float(np.max(abs(origins-O))),rescale_direction_error=float(np.max(abs(ds-D))),rescale_foot_error=float(np.max(abs(fs-foot))),null_incidence_residual=float(res),max_observation=float(I.max()))
assert results['foot_error']<1e-12 and results['quadrature_max_abs_error']<1e-10 and results['cartesian_max_abs_error']<1e-12 and res<1e-12
(ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n'); print(json.dumps(results,indent=2))
