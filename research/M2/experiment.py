import numpy as np
from scipy.linalg import expm
from PIL import Image
import time,json
from pathlib import Path
P=Path(__file__).parent
rng=np.random.default_rng(42)
I=np.eye(2); O=np.zeros((2,2)); J=np.block([[O,I],[I,O]])
def X(p):
 x,y,z=np.moveaxis(np.asarray(p),-1,0)
 return np.stack([z,x-1j*y,x+1j*y,-z],-1).reshape((*x.shape,2,2))
def lift(H,p):return np.concatenate([1j*np.einsum('...ij,...j->...i',H,p),p],-1)
def project(z):
 k=np.argmax(abs(z),axis=-1);return z/np.take_along_axis(z,k[...,None],-1)
def recover(W):
 k=np.argmax(abs(np.diagonal(W,axis1=-2,axis2=-1)),axis=-1);z=W[np.arange(len(W)),:,k]; z=project(z)
 target=z[:,:,None]*z[:,None,:]; a=W[np.arange(len(W)),k,k];err=np.max(abs(W/a[:,None,None]-target),axis=(1,2));return z,err
# Full 15-dimensional Lie algebra in off-diagonal J convention: diagonal A,-A†, off-diagonals anti-Hermitian, Im tr A=0.
def generator():
 A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2));A-=1j*np.trace(A).imag/2*I
 B=X(rng.normal(size=3))+rng.normal()*I; C=X(rng.normal(size=3))+rng.normal()*I
 return np.block([[A,1j*B],[1j*C,-A.conj().T]])
res={}; checks=0
def check(name,value,tol=1e-10):
 global checks
 value=float(value);assert value<tol,(name,value);res[name]=max(res.get(name,0),value);checks+=1
for _ in range(32):
 M=expm(.15*generator());check('metric',np.max(abs(M.conj().T@J@M-J)));check('determinant',abs(np.linalg.det(M)-1))
 H=X(rng.normal(size=3))+.2*I; pi=rng.normal(size=(12,2))+1j*rng.normal(size=(12,2));z=lift(H,pi);zt=z@M.T
 A,B,C,D=M[:2,:2],M[:2,2:],M[2:,:2],M[2:,2:];den=1j*C@H+D; assert np.linalg.cond(den)<100
 Ht=(A@H-1j*B)@np.linalg.inv(den);check('hermitian_event',np.max(abs(Ht-Ht.conj().T)));check('incidence',np.max(abs(zt-lift(Ht,zt[:,2:]))));check('null',np.max(abs(np.einsum('ri,ij,rj->r',zt.conj(),J,zt))))
 W=z[:,:,None]*z[:,None,:];Wt=np.einsum('ij,rjk,lk->ril',M,W,M);check('symmetric_square',np.max(abs(Wt-zt[:,:,None]*zt[:,None,:])));zr,err=recover(Wt);check('recovery',np.max(abs(zr-project(zt))));check('image_constraint',max(err)); bad=Wt.copy();bad[:,0,0]+=1;assert np.all(recover(bad)[1]>1e-9);checks+=1
# M1 same geometry and observation, factor incidence polynomial in spatial coordinates.
N=112; camera=np.array([0.,0.,-4.]);u,v=np.meshgrid(np.linspace(-.65,.65,N),np.linspace(.65,-.65,N));d=np.stack([u.ravel(),v.ravel(),np.ones(N*N)],1);d/=np.linalg.norm(d,axis=1)[:,None];pi=np.stack([(-d[:,0]+1j*d[:,1])/(1+d[:,2]),np.ones(len(d))],1);z=lift(X(camera),pi);t=np.linspace(0,2*np.pi,120,endpoint=False);pts=np.concatenate([np.stack([np.cos(t),np.sin(t),.45*np.sin(2*t)],1),np.stack([.65*np.cos(t),.40*np.sin(2*t),.65*np.sin(t)],1)]);colors=np.repeat([[.03,.9,1.],[1.,.65,.03]],120,axis=0);q=pts-camera;dist=np.sum(q*q,1);xp=X(pts); sig=.1
# det(pi, omega-iX pi) = det(pi,omega) -i[(x+iy)a²-2zab-(x-iy)b²]
def coefficients(z):
 a,b=z[:,2:].T;om=z[:,:2];n=abs(a)**2+abs(b)**2
 return np.stack([a*om[:,1]-b*om[:,0],-1j*(a*a-b*b),a*a+b*b,2j*a*b],1)/n[:,None]
F=coefficients(z);P4=np.column_stack([np.ones(len(pts)),pts]);
def evaluate(mode):
 out=[]
 for i in range(0,len(z),256):
  sl=slice(i,i+256); p=pi[sl]; par=d[sl]@q.T
  if mode=='direct':
   r=z[sl,None,:2]-1j*np.einsum('pij,rj->rpi',xp,p);det=p[:,None,0]*r[:,:,1]-p[:,None,1]*r[:,:,0];perp=abs(det)**2/np.sum(abs(p)**2,1)[:,None]**2
  elif mode=='factorized':perp=abs(F[sl]@P4.T)**2
  else:perp=np.maximum(dist-par**2,0)
  out.append((np.exp(-perp/(2*sig**2))*(par>0)/(1+dist))@colors)
 return np.concatenate(out)
images={}; times={}
for mode in ['direct','factorized','cartesian']:
 evaluate(mode); samples=[]
 for _ in range(5):
  s=time.perf_counter();y=evaluate(mode);samples.append(time.perf_counter()-s)
 images[mode]=y;times[mode]=samples
 im=np.uint8(np.clip((1-np.exp(-y*2.4))**.65,0,1)*255).reshape(N,N,3);Image.fromarray(im).resize((448,448),Image.Resampling.NEAREST).save(P/(mode+'.png'))
check('factorized_image',np.max(abs(images['direct']-images['factorized'])));check('cartesian_image',np.max(abs(images['direct']-images['cartesian'])))
# Dual moment contraction: separate smooth quadratic incidence observable, NOT Gaussian image.
# Weighted sum |F P|² = F M F†, scene moments M=sum w PP^T.
w=1/(1+dist); moment=P4.T@(w[:,None]*P4); ref=np.sum(abs(F@P4.T)**2*w,1); dual=np.einsum('ri,ij,rj->r',F,moment,F.conj()).real;check('dual_quadratic',np.max(abs(ref-dual)),1e-9)
res.update(checks=checks,timings_seconds=times,median_ms={k:1000*float(np.median(v)) for k,v in times.items()},pixels=len(z),sources=len(pts),quadratic_pair_terms=len(z)*len(pts),quadratic_moment_contraction_terms=len(z)*16,quadratic_moment_build_terms=len(pts)*16)
(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
