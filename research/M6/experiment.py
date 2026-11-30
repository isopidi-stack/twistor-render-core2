import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.special import ive
from PIL import Image
import time,json,math
from pathlib import Path
P=Path(__file__).parent; rng=np.random.default_rng(61); L=24; J=12; N=256; sig=.19
# Two separate exact transverse Robinson bundles, sampled on radial rings.
r=np.linspace(.025,.36,J); theta=rng.uniform(-np.pi,np.pi,(2,J,N)); u=r[None,:,None]*np.exp(1j*theta)
w=(1+.65*np.cos(3*theta)+.2*np.sin(7*theta))/(2*J*N); centers=np.array([-.27+.08j,.28-.08j]); w=w.astype(float)
axis=np.linspace(-.85,.85,80); X,Y=np.meshgrid(axis,axis); p=(X+1j*Y).ravel(); sections=np.linspace(0,1.2,7)
# angular moments on each exact ring, no radial binning.
t=time.perf_counter(); H=np.stack([np.sum(w*np.exp(1j*l*theta),axis=-1) for l in range(L+1)],axis=-1); build=time.perf_counter()-t

def geometry(s): return 1-1j*s/np.sqrt(1-r*r)
def direct(s,shift=0j):
 q=geometry(s); out=[]
 for b in range(2):
  v=(centers[b]+shift+u[b]*q[:,None]).ravel(); ww=w[b].ravel(); out.append(np.concatenate([np.exp(-abs(pp[:,None]-v)**2/(2*sig**2))@ww for pp in np.array_split(p+shift,40)]))
 return np.stack(out,axis=1)
def collective(s,eps=1e-9,shift=0j,cap=L):
 q=geometry(s); R=r*abs(q); phase=np.angle(q); out=[]; maxbound=0.; counts=np.zeros(L+1,int)
 for b in range(2):
  z=(p+shift)-(centers[b]+shift); rho=abs(z); phi=np.angle(z); x=rho[:,None]*R[None,:]/sig**2; base=np.exp(-(rho[:,None]-R[None,:])**2/(2*sig**2)); mass=H[b,:,0].real
  # I_l(x) <= exp(x)*(x/2)^l/l!, from series and I_0<=exp(x). Geometric tail if x/2/(l+2)<1.
  # sharpen using I_l <= I_0*(x/2)^l/l! and scaled I_0.
  b0=base*ive(0,x); term=np.ones_like(x); bound=np.full(len(p),np.inf); needed=np.full(len(p),cap,int)
  for l in range(cap+1):
   term=term*x/(2*(l+1)); ratio=x/(2*(l+2)); tail=np.where(ratio<1,2*b0*term/np.maximum(1-ratio,1e-300),np.inf); bb=tail@mass
   hit=(bound==np.inf)&(bb<=eps); needed[hit]=l;bound[hit]=bb[hit]
  # fallback for pixels not enclosed at cap: direct summation
  val=b0@mass
  for l in range(1,cap+1):
   ix=np.flatnonzero(needed>=l); zz=2*base[ix]*ive(l,x[ix])*np.real(np.exp(1j*l*(phase[None,:]-phi[ix,None]))*H[b,:,l]);val[ix]+=zz.sum(1)
  bad=~np.isfinite(bound)
  if bad.any():
   v=(centers[b]+shift+u[b]*q[:,None]).ravel(); val[bad]=np.exp(-abs((p[bad]+shift)[:,None]-v)**2/(2*sig**2))@w[b].ravel();bound[bad]=0
  maxbound=max(maxbound,float(bound.max())); counts+=np.bincount(needed,minlength=L+1);out.append(val)
 return np.stack(out,1),maxbound,counts.tolist(),int(sum(counts[1:]))
def timed(f):
 t=time.perf_counter();v=f();return v,time.perf_counter()-t
A=0;B=0;rows=[]
for s in sections:
 a,td=timed(lambda:direct(s)); (b,bd,c,_),tc=timed(lambda:collective(s)); err=float(abs(a-b).max());assert err<=bd+2e-14; A=A+a/len(sections);B=B+b/len(sections);rows.append(dict(s=float(s),error=err,bound=bd,direct_s=td,collective_s=tc,sector_histogram=c))
# coordinate covariance: translate both centers and detector; geometry unchanged.
a=collective(.6)[0];b=collective(.6,shift=2.5-1.7j)[0];cov=float(abs(a-b).max());assert cov<1e-14
# exact four-cardinal counterexample to permanent radial collapse, Gaussian observer offset.
z=.25*np.array([1,1j,-1,-1j]); h=np.array([1,-1,1,-1]); obs=lambda p:float(np.exp(-abs(p-z)**2/(2*sig**2))@h); assert abs(obs(0))<1e-15 and abs(obs(.3))>.01
for name,a in [('reference',A),('adaptive',B)]:
 rgb=np.stack([a[:,1],.7*a[:,0]+.6*a[:,1],a[:,0]],1);Image.fromarray(np.uint8(np.clip(rgb*7,0,1)*255).reshape(80,80,3)).resize((400,400)).save(P/(name+'.png'))
res=dict(sources=2*J*N,rings_per_bundle=J,build_s=build,sections=rows,integrated_error=float(abs(A-B).max()),covariance_error=cov,centered_perturbation=obs(0),displaced_perturbation=obs(.3),image_equal=bool(np.array_equal(np.asarray(Image.open(P/'reference.png')),np.asarray(Image.open(P/'adaptive.png')))))
(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps({k:v for k,v in res.items() if k!='sections'},indent=2));print([(x['s'],x['error'],x['bound'],x['direct_s'],x['collective_s']) for x in rows]);print(np.sum([x['sector_histogram'] for x in rows],axis=0))
