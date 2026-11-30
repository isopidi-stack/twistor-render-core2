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
# Interval error: |E-Ehat| <= (1-exp(-tau))* max |S(t)-Sbar|.
# Bound variation via component log-density slopes relative to a common slope.
# S'(t)=sum p_i (S_i-S(t))*l_i'(t), covariance bound <= range(S)*range(l')/4.
# Also bound via component masses: |E-Ehat| <= tau*(1-exp(-tau))*range(S)
# (attenuation deviation from its optical-depth mean <= 1-exp(-tau)).
# Use latter bound with per-component color deviations for tighter rare-component behavior.
from scipy.special import ndtr
from dataclasses import dataclass
import heapq
@dataclass
class Node:
 l:float; r:float; tau:float; e:np.ndarray; bound:float; prefix:float; children:object=None
class Tree:
 def __init__(self,A,p,a):
  self.A=A;self.p=p;self.a=a;self.rootA=np.sqrt(A);self.scale=a*np.sqrt(2*np.pi/A);self.count=0
  self.root=self.node(0.,10.,1.)
 def node(self,l,r,prefix):
  x=self.rootA*(l-self.p);y=self.rootA*(r-self.p)
  mass=self.scale*np.where(x>0,ndtr(-x)-ndtr(-y),ndtr(y)-ndtr(x));mass=np.maximum(mass,0);tau=float(mass.sum()); self.count+=1
  S=mass@source/tau if tau else np.zeros(3); k=-np.expm1(-tau)
  # Integral of |j-Sbar alpha| bounded by sum component optical depths times color deviation.
  # Subtract constant from attenuation using zero integral of j-Sbar alpha;
  # midpoint of attenuation range gives factor k/2.
  b=float(k*.5*np.max(mass@abs(source-S)))
  return Node(l,r,tau,k*S,b,prefix)
 def split(self,n):
  if n.children is None:
   mid=(n.l+n.r)/2; a=self.node(n.l,mid,n.prefix);b=self.node(mid,n.r,n.prefix*np.exp(-a.tau));n.children=(a,b)
  return n.children
 def evaluate(self,tol,weighted=True):
  # Always start from root; cached children can be reused even for changed tolerance.
  def cost(n):return n.bound*(n.prefix if weighted else 1.)
  serial=0;heap=[(-cost(self.root),serial,self.root)];total=cost(self.root); E=self.root.e.copy()
  while total>tol and len(heap)<8192:
   neg,_,n=heapq.heappop(heap);total+=neg; E-=n.prefix*n.e
   for c in self.split(n):
    serial+=1;v=cost(c);total+=v;E+=c.prefix*c.e;heapq.heappush(heap,(-v,serial,c))
  return E,max(total,0.),len(heap)
# 32x32 subset of original 96x96 camera, same rays and scene.
sel=np.arange(W*H).reshape(H,W)[1::3,1::3].ravel();A,p,a=coeff(D[sel],origins[sel]);trees=[Tree(*v) for v in zip(A,p,a)]
results={}; images={};
for tol in (1e-4,1e-6,1e-5):
 before=sum(t.count for t in trees);st=perf_counter();v=[t.evaluate(tol) for t in trees];elapsed=perf_counter()-st
 E=np.array([x[0] for x in v]);bound=np.array([x[1] for x in v]);leaves=np.array([x[2] for x in v]);images[tol]=E
 results[str(tol)]=dict(seconds=elapsed,new_nodes=sum(t.count for t in trees)-before,leaves=int(leaves.sum()),max_leaves=int(leaves.max()),max_bound=float(bound.max()))
 assert bound.max()<=tol*(1+1e-10)
# independent ODE on 20 rays, including highest brightness
idx=np.unique(np.r_[rng.choice(len(sel),12,replace=False),np.argsort(images[1e-6].max(1))[-8:]])
ref=np.array([oracle(sel[i])[0] for i in idx]);
for tol in images:results[str(tol)]['oracle_max_error']=float(np.max(abs(images[tol][idx]-ref)))
# Compare weighted and unweighted on same rays, fresh trees
st=perf_counter();un=[Tree(*v).evaluate(1e-6,False) for v in zip(A,p,a)]; untime=perf_counter()-st
# uniform at several resolutions, independent sampled oracle and full difference to adaptive
uniform={}
for k in (64,256,1024):
 st=perf_counter();e,t=render(D[sel],origins[sel],k);elapsed=perf_counter()-st
 uniform[str(k)]=dict(seconds=elapsed,intervals=k*len(sel),oracle_max_error=float(np.max(abs(e[idx]-ref))),adaptive_max_difference=float(np.max(abs(e-images[1e-6]))))
 if k==1024:reference=e
for name,img in [('adaptive.png',images[1e-6]),('uniform.png',reference)]:Image.fromarray(np.uint8(np.clip(img.reshape(32,32,3),0,1)**.65*255+.5)).resize((256,256),Image.Resampling.NEAREST).save(ROOT/name)
r=dict(pixels=len(sel),oracle_rays=len(idx),adaptive=results,unweighted=dict(seconds=untime,leaves=sum(x[2] for x in un)),uniform=uniform,max_full_difference=float(np.max(abs(reference-images[1e-6]))),max_optical_depth=max(t.root.tau for t in trees),total_cached_nodes=sum(t.count for t in trees));(ROOT/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
