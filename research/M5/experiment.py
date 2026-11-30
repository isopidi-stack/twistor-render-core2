import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, math, time,json
from pathlib import Path
from PIL import Image
from fractions import Fraction as Q
P=Path(__file__).parent; K=18; R=.25; sig=.45; Bmax=1/math.sqrt(1-R*R)-1
rng=np.random.default_rng(30); N=4096
r=R*np.sqrt(rng.random(N)); th=rng.uniform(0,2*np.pi,N); u=r*np.exp(1j*th); W=np.stack([.5+.45*np.cos(3*th),.5+.45*np.sin(5*th)],1)/N
axis=np.linspace(-.6,.6,96); X,Y=np.meshgrid(axis,axis); p=(X+1j*Y).ravel(); powers=p[:,None]**np.arange(K+1)
L=np.zeros(((K+1)**2,(K+1)**2))
for k in range(K+1):
 for m in range(k+1):
  for n in range(k+1):L[(k-m)*(K+1)+k-n,m*(K+1)+n]+=(-1/(2*sig**2))**k/math.factorial(k)*math.comb(k,m)*math.comb(k,n)*(-1)**(m+n)
def observe(M):
 C=(L@M.reshape(-1,2)).reshape(K+1,K+1,2);return np.einsum('pa,abc,pb->pc',powers,C,powers.conj(),optimize=True).real
def timed(fn,n=3):
 fn(); ts=[]
 for _ in range(n):
  t=time.perf_counter(); v=fn();ts.append(time.perf_counter()-t)
 return v,float(np.median(ts))
def build(u,W):
 a=1/np.sqrt(1-abs(u)**2);t=(a-1)/Bmax; H=[]
 for l in range(K+1):
  k=K-l; z=(u/R)**l/a**(2*k); v=t[:,None]**np.arange(4*k+l+1); h=v.T@(W*z[:,None]); H.append(h.real if l==0 else h)
 return H
# normalized radial identity: |u/R|² = t*(2+Bmax*t)*Bmax/(R²*a²)
from numpy.polynomial.polynomial import polymul,polypow
base=np.array([0,2*Bmax/R**2,Bmax**2/R**2]); ap=np.array([1,Bmax]); radial={}
for l in range(K+1):
 for k in range(K-l+1):radial[l,k]=polymul(polypow(base,k),polypow(ap,2*(K-l-k)))
def transport(H,s):
 pp=[np.array([math.comb(m,j)*(1-1j*s)**(m-j)*(-1j*s*Bmax)**j for j in range(m+1)]) for m in range(K+1)]; M=np.zeros((K+1,K+1,2),complex)
 for l in range(K+1):
  for k in range(K-l+1):
   m=k+l;n=k;c=polymul(radial[l,k],polymul(pp[m],pp[n].conj()));v=R**(m+n)*(c@H[l][:len(c)]);M[m,n]=v;M[n,m]=v.conj()
 return M
def rebuild(u,W,s):
 v=u*(1-1j*s/np.sqrt(1-abs(u)**2));vp=v[:,None]**np.arange(K+1);return np.stack([vp.T@(W[:,c,None]*vp.conj()) for c in range(2)],-1)
def direct(u,W,s):
 v=u*(1-1j*s/np.sqrt(1-abs(u)**2));return np.concatenate([np.exp(-abs(x[:,None]-v[None,:])**2/(2*sig**2))@W for x in np.array_split(p,48)])
# Exact rational radial identity on rational a>=1; r²=1-a^-2, no square root needed.
checks=0
for a in [Q(1),Q(5,4),Q(13,12),Q(7,3)]:
 for l in range(K+1):
  h=K-l
  for k in range(h+1):
   for j in range(l+2*k+1):
    assert (1-a**-2)**k*a**j == (a*a-1)**k*a**(2*(h-k)+j)/a**(2*h);checks+=1
# Exact observer counterexample: angular signed mode on rational four cardinal directions.
z=np.array([1,1j,-1,-1j]); delta=np.array([1,-1,1,-1]); assert sum(delta)==0 and sum(delta*z)==0 and sum(delta*z**2)==4
H,tbuild=timed(lambda:build(u,W)); frames=[]
for s in [0,.5,1,1.5]:
 M,tm=timed(lambda:transport(H,s)); ref,tr=timed(lambda:rebuild(u,W,s)); a,td=timed(lambda:direct(u,W,s)); b,tc=timed(lambda:observe(transport(H,s))); c,tre=timed(lambda:observe(rebuild(u,W,s))); me=float(np.max(abs(M-ref))); err=float(np.max(abs(a-b))); diff=float(np.max(abs(b-c)));assert me<1e-12 and diff<1e-10
 T=(max(abs(p))+R*math.sqrt(1+s*s/(1-R*R)))**2/(2*sig**2); tail=T**(K+1)/math.factorial(K+1)*max(W.sum(0));assert err<=tail+1e-10
 frames.append(dict(s=s,moment_error=me,detector_error=err,rebuild_detector_difference=diff,tail=tail,direct_seconds=td,collective_seconds=tc,rebuild_collective_seconds=tre,transport_seconds=tm,rebuild_seconds=tr))
 if s==1:
  for name,img in [('reference',a),('compressed',b)]:
   rgb=np.stack([img[:,1],.75*img[:,0]+.4*img[:,1],img[:,0]],1);Image.fromarray(np.uint8(np.clip(rgb*1.8,0,1)*255).reshape(96,96,3)).resize((384,384),Image.Resampling.NEAREST).save(P/(name+'.png'))
# Radial observers only use diagonal moments; verify on asymmetrical source weights, no imposed symmetry.
M=transport(H,1); radial_err=float(np.max(abs(np.diagonal(M,axis1=0,axis2=1)-np.diagonal(rebuild(u,W,1),axis1=0,axis2=1))));assert radial_err<1e-12
scaling=[]
for n in [4096,16384,65536]:
 uu=np.resize(u,n);ww=np.resize(W,(n,2))*N/n # repeated sources, disclosed timing workload
 hh,tb=timed(lambda:build(uu,ww),2);_,tt=timed(lambda:transport(hh,1));_,rr=timed(lambda:rebuild(uu,ww,1));scaling.append(dict(N=n,build_seconds=tb,transport_seconds=tt,rebuild_seconds=rr,break_even_frames=tb/(rr-tt) if rr>tt else None))
res=dict(exact_radial_checks=checks,stored_bytes=sum(h.nbytes for h in H),radial_only_bytes=H[0].nbytes,full_M4_bytes=219488,build_seconds=tbuild,frames=frames,radial_error=radial_err,scaling=scaling,sector_lengths=[len(h) for h in H]);(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
