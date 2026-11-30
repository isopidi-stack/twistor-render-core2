import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, math, time, json
from pathlib import Path
from PIL import Image
from fractions import Fraction as Q
P=Path(__file__).parent
rng=np.random.default_rng(30); N=4096; R=.25; sig=.45; K=18
r=R*np.sqrt(rng.random(N)); th=rng.uniform(0,2*np.pi,N); u=r*np.exp(1j*th)
W=np.stack([.5+.45*np.cos(3*th),.5+.45*np.sin(5*th)],1)/N
A=1/np.sqrt(1-r*r); axis=np.linspace(-.6,.6,96); X,Y=np.meshgrid(axis,axis); p=(X+1j*Y).ravel(); powers=p[:,None]**np.arange(K+1)
def exact(u,s): return u*(1-1j*s/np.sqrt(1-abs(u)**2))
def approx(u,s,k): return u*(1-1j*s*sum(math.comb(2*j,j)/4**j*abs(u)**(2*j) for j in range(k+1)))
def direct(v): return np.concatenate([np.exp(-abs(x[:,None]-v[None,:])**2/(2*sig**2))@W for x in np.array_split(p,48)])
def timed(fn,n=3):
 fn(); ts=[]
 for _ in range(n):
  t=time.perf_counter(); v=fn(); ts.append(time.perf_counter()-t)
 return v,float(np.median(ts))
# Use scaled radial coordinate B=A-1 for numerical stability, and normalized u/R.
# B in [0,Bmax], store moments of u^m conjugate(u)^n B^j, j<=m+n.
B=A-1; Bmax=1/math.sqrt(1-R*R)-1
up=(u/R)[:,None]**np.arange(K+1); bp=(B/Bmax)[:,None]**np.arange(2*K+1)
# Coefficient of B^j in (1-is-is B)^m (1+is+is B)^n; actual stored moments scaled.
def build():
 H={}
 for m in range(K+1):
  for n in range(K+1):
   H[m,n]=(up[:,m]*up[:,n].conj())@((W[:,None,:]*bp[:,:m+n+1,None]).reshape(N,-1))
   H[m,n]=H[m,n].reshape(m+n+1,2)
 return H
H,tbuild=timed(build,2)
def transport(s):
 q=1-1j*s; c=-1j*s*Bmax
 pp=[np.array([math.comb(m,j)*q**(m-j)*c**j for j in range(m+1)]) for m in range(K+1)]
 return np.array([[R**(m+n)*(np.convolve(pp[m],pp[n].conj())@H[m,n]) for n in range(K+1)] for m in range(K+1)])
# Precompute linear mapping from moments to detector polynomial coefficients.
L=np.zeros(((K+1)**2,(K+1)**2))
for k in range(K+1):
 f=(-1/(2*sig**2))**k/math.factorial(k)
 for m in range(k+1):
  for n in range(k+1): L[(k-m)*(K+1)+k-n,m*(K+1)+n]+=f*math.comb(k,m)*math.comb(k,n)*(-1)**(m+n)
def observe(M):
 C=(L@M.reshape(-1,2)).reshape(K+1,K+1,2)
 return np.einsum('pa,abc,pb->pc',powers,C,powers.conj(),optimize=True).real
def rebuild(s):
 v=exact(u,s); vp=v[:,None]**np.arange(K+1)
 return np.stack([vp.T@(W[:,c,None]*vp.conj()) for c in range(2)],axis=-1)
# Exact rational identity for nonlinear lifted transport on rational complex coordinates and independent rational radial factor.
checks=0
for x in range(-2,3):
 for y in range(-2,3):
  # Gaussian rational via sympy-free pair arithmetic
  z=(Q(x,7),Q(y,7))
  def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
  def add(a,b):return(a[0]+b[0],a[1]+b[1])
  def pw(a,n):
   v=(Q(1),Q(0))
   for _ in range(n):v=mul(v,a)
   return v
  for s in [Q(-1),Q(1,3),Q(2)]:
   for b in [Q(0),Q(1,8),Q(1,2)]:
    q=(Q(1),-s); c=(Q(0),-s*b); v=mul(z,add(q,c))
    for m in range(5):
     rhs=(Q(0),Q(0))
     for j in range(m+1):rhs=add(rhs,mul((Q(math.comb(m,j)),Q(0)),mul(pw(q,m-j),pw(c,j))))
     assert pw(v,m)==mul(pw(z,m),rhs);checks+=1
# angular equivariance and off-axis remainder: map F(x)=x+s J x / sqrt(1-|x|²), J rotates -90.
J=np.array([[0,1],[-1,0]])
def jac(c,s):
 r2=c@c; a=(1-r2)**(-.5);return np.eye(2)+s*J@(a*np.eye(2)+a**3*np.outer(c,c))
rows=[]
for center in [0.,.3,.65]:
 for h in [.125,.0625,.03125,.015625]:
  angles=np.linspace(0,2*np.pi,256,endpoint=False); d=h*np.stack([np.cos(angles),np.sin(angles)],1); c=np.array([center,0]); v=c+d
  pred=exact(complex(center),1)+(d@jac(c,1).T)@np.array([1,1j]); err=float(max(abs(exact(v@np.array([1,1j]),1)-pred)))
  rows.append(dict(center=center,radius=h,error=err))
orders=[]
for k in range(5):
 v=approx(u,1,k); err=float(max(abs(v-exact(u,1)))); bound=R*(R*R)**(k+1)/(1-R*R); assert err<=bound+1e-14
 orders.append(dict(order=2*k+1,max_geometry_error=err,analytic_bound=bound,detector_error=float(max(abs(direct(v)-direct(exact(u,1))).ravel()))))
rotation=float(max(abs(exact(u*np.exp(.713j),1)-exact(u,1)*np.exp(.713j))));assert rotation<1e-14
frames=[]
for s in [0.,.5,1.,1.5]:
 a,td=timed(lambda:direct(exact(u,s))); M,tm=timed(lambda:transport(s)); ref,tr=timed(lambda:rebuild(s)); b,tc=timed(lambda:observe(transport(s))); d,tre=timed(lambda:observe(rebuild(s)))
 err=float(np.max(abs(a-b))); me=float(np.max(abs(M-ref))); T=(max(abs(p))+R*math.sqrt(1+s*s/(1-R*R)))**2/(2*sig**2); bound=float(T**(K+1)/math.factorial(K+1)*max(W.sum(0)))
 assert err<=bound+1e-11 and me<1e-13
 frames.append(dict(s=s,direct_seconds=td,collective_seconds=tc,rebuild_collective_seconds=tre,transport_seconds=tm,rebuild_seconds=tr,max_error=err,analytic_gaussian_tail=bound,moment_error=me))
 if s==1:
  for name,img in [('finite_reference',a),('lifted_collective',b)]:
   rgb=np.stack([img[:,1],.75*img[:,0]+.4*img[:,1],img[:,0]],1); Image.fromarray(np.uint8(np.clip(rgb*1.8,0,1)*255).reshape(96,96,3)).resize((384,384),Image.Resampling.NEAREST).save(P/(name+'.png'))
  e=np.max(abs(a-b),axis=1).reshape(96,96);Image.fromarray(np.uint8(e/e.max()*255)).resize((384,384)).save(P/'error_map.png')
res=dict(exact_checks=checks,rotation_error=rotation,N=N,pixels=len(p),K=K,build_seconds=tbuild,stored_complex_values=sum(v.size for v in H.values()),moment_bytes=sum(v.nbytes for v in H.values()),off_axis=rows,orders=orders,frames=frames)
(P/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
