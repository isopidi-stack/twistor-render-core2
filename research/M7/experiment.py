import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,time,json,hashlib,zipfile
from pathlib import Path
from PIL import Image
P=Path(__file__).parent; rng=np.random.default_rng(61); J=12; N=256; sig=.19
r=np.linspace(.025,.36,J); theta=rng.uniform(-np.pi,np.pi,(2,J,N));u=r[None,:,None]*np.exp(1j*theta); w=(1+.65*np.cos(3*theta)+.2*np.sin(7*theta))/(2*J*N);centers=np.array([-.27+.08j,.28-.08j]);axis=np.linspace(-.85,.85,80);h=axis[1]-axis[0]; X,Y=np.meshgrid(axis,axis);p=(X+1j*Y).ravel();sections=np.linspace(0,1.2,7)
def points(s,b):return (centers[b]+u[b]*(1-1j*s/np.sqrt(1-r*r))[:,None]).ravel()
def direct(s,shift=0j):
 return np.stack([np.concatenate([np.exp(-abs(pp[:,None]+shift-points(s,b))**2/(2*sig**2))@w[b].ravel() for pp in np.array_split(p,40)]).reshape(80,80) for b in range(2)],-1)
def sep(s,shift=0j,axes=None):
 x,y=axes if axes is not None else (axis+shift.real,axis+shift.imag);out=[]
 for b in range(2):
  v=points(s,b);kx=np.exp(-(x[:,None]-v.real)**2/(2*sig**2));ky=np.exp(-(y[:,None]-v.imag)**2/(2*sig**2));out.append((ky*w[b].ravel())@kx.T)
 return np.stack(out,-1)
def timed(f,n=3):
 f();ts=[]
 for _ in range(n):
  t=time.perf_counter();a=f();ts.append(time.perf_counter()-t)
 return a,float(np.median(ts))
rows=[]; A=[];B=[]
for s in sections:
 a,td=timed(lambda:direct(s));b,tf=timed(lambda:sep(s));err=float(abs(a-b).max());assert err<2e-14;rows.append(dict(s=float(s),direct_s=td,separable_s=tf,error=err));A.append(a);B.append(b)
# Reusable local detector atlas, same orientation, spacing and physical kernel.
margin=12;ext=axis[0]+h*np.arange(-margin,80+margin); shifts=[(i,j) for i,j in [(-12,-8),(-8,7),(0,0),(4,-9),(12,12),(9,3),(-2,6),(7,-4)]]
s=.6
atlas,tbuild=timed(lambda:sep(s,axes=(ext,ext)))
def crop(i,j):return atlas[margin+j:margin+j+80,margin+i:margin+i+80,:]
errs=[]
for i,j in shifts:
 a=direct(s,h*complex(i,j));errs.append(float(abs(a-crop(i,j)).max()));assert errs[-1]<2e-14
_,trebuild=timed(lambda:[sep(s,h*complex(i,j)) for i,j in shifts]);_,tcrop=timed(lambda:[crop(i,j).copy() for i,j in shifts],20)
# Off-grid positions are not equivalent to a cached crop. No interpolation is used for correct fallback.
off=h*complex(.5,.5); offref=direct(s,off); offerr=float(abs(offref-crop(0,0)).max());fallback=float(abs(offref-sep(s,off)).max());assert fallback<2e-14 and offerr>1e-5
# Rotate observer coordinates: Gaussian is invariant only when source and observer rotate jointly.
v=points(.6,0); z=p[:257]; lam=np.exp(.73j);t=2.3-1.4j
orig=np.exp(-abs(z[:,None]-v)**2/(2*sig**2))@w[0].ravel();cov=np.exp(-abs((lam*z+t)[:,None]-(lam*v+t))**2/(2*sig**2))@w[0].ravel();cov_err=float(abs(orig-cov).max());assert cov_err<2e-14
# Distinct random angles, scaling benchmark, fixed detector and exact separability.
scale=[]
for n in (1024,4096,16384):
 rr=rng.uniform(.01,.36,n);v=rr*np.exp(1j*rng.uniform(-np.pi,np.pi,n))*(1-1j*.6/np.sqrt(1-rr*rr));ww=rng.uniform(.1,1,n);ww/=ww.sum()
 def d():return np.concatenate([np.exp(-abs(pp[:,None]-v)**2/(2*sig**2))@ww for pp in np.array_split(p,80)]).reshape(80,80)
 def f():return (np.exp(-(axis[:,None]-v.imag)**2/(2*sig**2))*ww)@np.exp(-(axis[:,None]-v.real)**2/(2*sig**2)).T
 a,dt=timed(d);b,ft=timed(f);e=float(abs(a-b).max());assert e<2e-14;scale.append(dict(n=n,direct_s=dt,separable_s=ft,error=e))
for name,arr in [('reference',np.mean(A,0)),('separable',np.mean(B,0))]:
 rgb=np.stack([arr[:,:,1],.7*arr[:,:,0]+.6*arr[:,:,1],arr[:,:,0]],-1);Image.fromarray(np.uint8(np.clip(rgb*7,0,1)*255)).resize((400,400)).save(P/(name+'.png'))
res=dict(sections=rows,scaling=scale,atlas=dict(build_s=tbuild,rebuild_8_s=trebuild,crop_8_s=tcrop,max_error=max(errs),bytes=atlas.nbytes,off_grid_wrong_crop_error=offerr,off_grid_fallback_error=fallback),covariance_error=cov_err,image_equal=bool(np.array_equal(np.asarray(Image.open(P/'reference.png')),np.asarray(Image.open(P/'separable.png')))))
(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
