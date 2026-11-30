import numpy as np
from PIL import Image
import json,time
from pathlib import Path
OUT=Path(__file__).parent
rng=np.random.default_rng(42)
# X=tI+x.sigma, incidence omega=iX pi. Spatial ray direction is -Bloch(pi).
def X(p):
 x,y,z=np.moveaxis(np.asarray(p),-1,0)
 return np.stack([z,x-1j*y,x+1j*y,-z],axis=-1).reshape((*x.shape,2,2))
def lift(p,pi):
 return np.concatenate([1j*np.einsum('...ij,...j->...i',X(p),pi),pi],axis=-1)
def direction(pi):
 a,b=pi.T; n=abs(a)**2+abs(b)**2
 return -np.stack([2*(a.conj()*b).real,2*(a.conj()*b).imag,abs(a)**2-abs(b)**2],axis=-1)/n[:,None]
def render(Z,pts,colors,sigma=.10):
 pi=Z[:,2:]; om=Z[:,:2]; n=np.sum(abs(pi)**2,axis=1)
 # determinant with pi eliminates unknown real event time; for incident null rays its squared norm is perpendicular distance squared.
 r=om[:,None,:]-1j*np.einsum('pij,rj->rpi',X(pts),pi)
 det=pi[:,None,0]*r[:,:,1]-pi[:,None,1]*r[:,:,0]
 perp=abs(det)**2/n[:,None]**2
 # time-zero origin recovered from known camera anchor, used only for forward-domain and distance weight.
 d=direction(pi); q=pts-CAMERA
 par=d@q.T; dist=np.sum(q*q,axis=1)
 return (np.exp(-perp/(2*sigma*sigma))*(par>0)/(1+dist))@colors
def cart(Z,pts,colors,sigma=.10):
 d=direction(Z[:,2:]);q=pts-CAMERA; par=d@q.T
 dist=np.sum(q*q,axis=1); perp=np.maximum(dist-par**2,0)
 return (np.exp(-perp/(2*sigma*sigma))*(par>0)/(1+dist))@colors
CAMERA=np.array([0.,0.,-4.]); N=112
u,v=np.meshgrid(np.linspace(-.65,.65,N),np.linspace(.65,-.65,N)); d=np.stack([u.ravel(),v.ravel(),np.ones(N*N)],axis=1);d/=np.linalg.norm(d,axis=1)[:,None]
# choose spinor whose Bloch vector is -d, south chart stable here
pi=np.stack([(-d[:,0]+1j*d[:,1])/(1+d[:,2]),np.ones(len(d))],axis=1)
Z=lift(CAMERA,pi)
t=np.linspace(0,2*np.pi,120,endpoint=False)
pts=np.concatenate([np.stack([np.cos(t),np.sin(t),.45*np.sin(2*t)],1),np.stack([.65*np.cos(t),.40*np.sin(2*t),.65*np.sin(t)],1)])
colors=np.repeat([[.03,.9,1.],[1.,.65,.03]],120,axis=0)
def run(fn,z):return np.concatenate([fn(z[i:i+256],pts,colors) for i in range(0,len(z),256)])
def timed(fn,z):
 a=time.perf_counter(); y=run(fn,z);return y,time.perf_counter()-a
A,ta=timed(render,Z);B,tb=timed(cart,Z)
scale=(rng.normal(size=len(Z))+1j*rng.normal(size=len(Z)))[:,None]; C,tc=timed(render,Z*scale)
# translation SU(2,2), J off-diagonal, exact construction in floating point
J=np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])
a=np.array([.25,-.5,.125]); M=np.block([[np.eye(2),1j*X(a)],[np.zeros((2,2)),np.eye(2)]])
Zt=Z@M.T
# translation all scene and camera
orig=CAMERA.copy(); CAMERA=CAMERA+a
D=np.concatenate([render(Zt[i:i+256],pts+a,colors) for i in range(0,len(Zt),256)])
CAMERA=orig
# quadratic symmetric lift, image constraint and equivariance via rank-one symmetric tensor
z=Z[::113]; W=np.einsum('ri,rj->rij',z,z); Wt=np.einsum('ij,rjk,lk->ril',M,W,M); direct=np.einsum('ri,rj->rij',z@M.T,z@M.T)
# recover projective coordinates by pivot column, not square root
idx=np.argmax(abs(z),axis=1); recovered=W[np.arange(len(z)),:,idx]; recerr=np.max(abs(recovered/recovered[np.arange(len(z)),idx,None]-z/z[np.arange(len(z)),idx,None]))
# lift makes holomorphic quadratic observable linear; normalized squared magnitude is projective invariant
c=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); q=np.einsum('ri,ij,rj->r',z,c,z); ql=np.einsum('ij,rij->r',c,W)
res={'pixels':N*N,'point_sources':len(pts),'incidence_vs_cartesian_max_abs':float(np.max(abs(A-B))),'rescale_max_abs':float(np.max(abs(A-C))),'translation_max_abs':float(np.max(abs(A-D))),'su22_metric_max_abs':float(np.max(abs(M.conj().T@J@M-J))),'veronese_equivariance_max_abs':float(np.max(abs(Wt-direct))),'projective_recovery_max_abs':float(recerr),'quadratic_observer_max_abs':float(np.max(abs(q-ql))),'incidence_seconds_single_run':ta,'cartesian_seconds_single_run':tb,'rescaled_seconds_single_run':tc}
assert np.max(abs(direction(pi)-d))<1e-12
for k,val in res.items():
 if k.endswith('max_abs'): assert val<1e-10,(k,val)
for name,y in [('incidence',A),('cartesian',B)]:
 im=np.uint8(np.clip((1-np.exp(-y*2.4))**.65,0,1)*255).reshape(N,N,3);Image.fromarray(im).resize((448,448),Image.Resampling.NEAREST).save(OUT/(name+'.png'))
(OUT/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
