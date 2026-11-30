"""M9: ordered transfer on projective rays; M8 scene construction retained."""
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
W=H=96; xx,yy=np.meshgrid(np.linspace(-.43,.43,W),np.linspace(.43,-.43,H)); d=forward+xx[...,None]*right+yy[...,None]*up;d/=np.linalg.norm(d,axis=-1,keepdims=True); d=d.reshape(-1,3)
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
from scipy.special import erf
from scipy.integrate import solve_ivp
# scalar extinction, RGB source functions; camera-facing integration with near-to-far prefix.
alpha=np.full(n,3.0); source=colors*.7
# geometry coefficients in the ray parameter, exact optical depths per cell.
def coeff(dr,orig):
 delta=orig[:,None,:]-centers; A=np.einsum('pi,nij,pj->pn',dr,Q,dr); B=np.einsum('pi,nij,pnj->pn',dr,Q,delta); peak=-B/A
 v=delta+peak[:,:,None]*dr[:,None,:]; C=np.einsum('pni,nij,pnj->pn',v,Q,v); amp=np.exp(-C/2)*alpha
 return A,peak,amp
# integrate within finite camera interval; constant mixture source per cell, exact cell total optical depth.
def render(dr,orig,steps):
 out=np.empty((len(dr),3)); trans=np.empty(len(dr)); edges=np.linspace(0,10,steps+1)
 for lo in range(0,len(dr),128):
  hi=min(lo+128,len(dr)); A,p,a=coeff(dr[lo:hi],orig[lo:hi]); root=np.sqrt(A/2); scale=a*np.sqrt(np.pi/(2*A)); T=np.ones(hi-lo); E=np.zeros((hi-lo,3)); prev=erf(root*(edges[0]-p))
  for t in edges[1:]:
   cur=erf(root*(t-p)); tau=np.maximum(0,scale*(cur-prev)); prev=cur; total=tau.sum(1); weighted=tau@source; S=np.divide(weighted,total[:,None],out=np.zeros_like(weighted),where=total[:,None]>0); E+=T[:,None]*(-np.expm1(-total))[:,None]*S; T*=np.exp(-total)
  out[lo:hi]=E;trans[lo:hi]=T
 return out,trans
# independent ODE using original spatial densities (not Gaussian antiderivative)
def oracle(i):
 def rhs(t,y):
  v=O+t*d[i]-centers; den=alpha*np.exp(-.5*np.einsum('ni,nij,nj->n',v,Q,v)); return np.r_[-den.sum()*y[0],y[0]*(den@source)]
 sol=solve_ivp(rhs,(0,10),[1,0,0,0],rtol=2e-10,atol=2e-12,max_step=.02)
 assert sol.success
 return sol.y[1:,-1],sol.y[0,-1]
# full scene at 256 steps, convergence on selected pixels.
t=perf_counter(); I,T=render(D,origins,256); elapsed=perf_counter()-t
idx=np.unique(np.r_[rng.choice(len(D),20,replace=False),np.argsort(I.max(1))[-12:]])
ref=np.array([np.r_[e,t] for e,t in map(oracle,idx)])
errors={}; terr={}
for k in (64,128,256,512,1024):
 e,t=render(D[idx],origins[idx],k);errors[str(k)]=float(np.max(abs(e-ref[:,:3])));terr[str(k)]=float(np.max(abs(t-ref[:,3])))
# Whole-filament ordering fails for overlapping profiles. Identical profile, different colors, tau=1 each.
exact=(1-np.exp(-2))*np.array([.5,0,.5]); wrong=np.array([1-np.exp(-1),0,np.exp(-1)*(1-np.exp(-1))]); reverse=wrong[::-1]
# associative and adjoint checks on random scalar affine operators
maxassoc=0.;maxdual=0.
for _ in range(1000):
 a,b,c=[np.array([[rng.random(),rng.random()],[0,1.]]) for j in range(3)]; f=rng.random(2);g=rng.random(2); maxassoc=max(maxassoc,np.max(abs((a@b)@c-a@(b@c))));maxdual=max(maxdual,abs(g@(a@b@f)-(b.T@a.T@g)@f))
# compare projective and Cartesian on sampled rays; additive emission reference for visual context.
e,t=render(d[idx],np.broadcast_to(O,(len(idx),3)),256); cov=float(np.max(abs(e-I[idx])))
A,p,a=coeff(D,origins);tau=a*np.sqrt(np.pi/(2*A))*(erf(np.sqrt(A/2)*(10-p))-erf(-np.sqrt(A/2)*p)); add=tau@source
for name,img in [('ordered.png',I),('additive.png',add)]:
 Image.fromarray(np.uint8(np.clip(img.reshape(H,W,3),0,1)**.65*255+.5)).save(ROOT/name)
r=dict(pixels=W*H,filaments=n,steps=256,seconds=elapsed,oracle_rays=len(idx),emission_errors=errors,transmittance_errors=terr,cartesian_error=cov,associativity_error=float(maxassoc),dual_error=float(maxdual),overlap_exact=exact.tolist(),overlap_wrong=wrong.tolist(),overlap_reverse=reverse.tolist(),overlap_error=float(np.max(abs(exact-wrong))),min_transmittance=float(T.min()),max_emission=float(I.max()),additive_difference=float(np.max(abs(add-I))))
assert cov<1e-12 and errors['1024']<errors['64'] and terr['256']<1e-8 and maxdual<1e-12
(ROOT/'results.json').write_text(json.dumps(r,indent=2)+'\n'); print(json.dumps(r,indent=2))
