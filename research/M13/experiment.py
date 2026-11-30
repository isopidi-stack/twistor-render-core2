"""M13: signed differential optical histories, controlled cubic reconstruction."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import ast
from pathlib import Path
ROOT=Path(__file__).resolve().parent
tree=ast.parse((ROOT/'m11_source.py').read_text());cut=next(i for i,x in enumerate(tree.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='st' for t in x.targets));exec(compile(ast.Module(body=tree.body[:cut],type_ignores=[]),'m11_source.py','exec'))
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
# Exact operator product rule, using rational polynomial coefficients.
rng2=np.random.default_rng(123);checks=0
for _ in range(256):
 A=[np.array([[F(int(rng2.integers(-5,6)),7) for j in range(2)] for i in range(2)],object) for k in range(3)]
 B=[np.array([[F(int(rng2.integers(-5,6)),7) for j in range(2)] for i in range(2)],object) for k in range(3)]
 for k in range(3):
  direct=sum(A[i]@B[k-i] for i in range(k+1))*factorial(k)
  derivative=sum(comb(k,i)*(A[i]*factorial(i))@(B[k-i]*factorial(k-i)) for i in range(k+1))
  assert np.array_equal(direct,derivative);checks+=4

def directions(x,y):
 v=forward+x*right+y*up; n=np.linalg.norm(v)
 return v/n,right/n-v*x/n**3,-2*right*x/n**3-v/n**3+3*v*x*x/n**5

def jet(x,y):
 d,d1,d2=directions(x,y)
 def rhs(t,z):
  v=O+t*d-centers;v1=t*d1;v2=t*d2;qv=np.einsum('nij,nj->ni',Q,v)
  a=alpha*np.exp(-.5*np.einsum('ni,ni->n',v,qv));l1=-qv@v1;l2=-np.einsum('i,nij,j->n',v1,Q,v1)-qv@v2
  a1=a*l1;a2=a*(l1*l1+l2);A=[a.sum(),a1.sum(),a2.sum()];J=[a@source,a1@source,a2@source];z=z.reshape(3,4);T=z[:,0];dz=np.empty_like(z)
  for k in range(3):
   dz[k,0]=-sum(comb(k,i)*A[i]*T[k-i] for i in range(k+1));dz[k,1:]=sum(comb(k,i)*J[i]*T[k-i] for i in range(k+1))
  return dz.ravel()
 z=np.zeros(12);z[0]=1;sol=solve_ivp(rhs,(0,10),z,rtol=2e-10,atol=2e-12,max_step=.03,method='DOP853');assert sol.success;return sol.y[:,-1].reshape(3,4)

def scalar(x,y):
 d,_,_=directions(x,y)
 def rhs(t,z):
  v=O+t*d-centers;a=alpha*np.exp(-.5*np.einsum('ni,nij,nj->n',v,Q,v));return np.r_[-a.sum()*z[0],z[0]*(a@source)]
 sol=solve_ivp(rhs,(0,10),[1,0,0,0],rtol=2e-12,atol=2e-14,max_step=.025,method='DOP853');assert sol.success;return sol.y[:,-1]
# Bounds on derivatives of normalized direction on the camera chart: 1,3,12,60.
# Tensor derivative majorants for exp(-r^2/2) and localized lower radius per t slab.
slab=np.linspace(0,10,81);lo=slab[:-1,None];hi=slab[1:,None];dt0=hi-lo;qnorm=np.sqrt(np.linalg.eigvalsh(Q)[:,-1]);Smax=float(source.max())
def envelope(x0,x1,y):
 xc=(x0+x1)/2;r=(x1-x0)/2;d,_,_=directions(xc,y);A,p,_=coeff(d[None],O[None]);A=A[0];p=p[0];v=O-centers+p[:,None]*d;C=np.einsum('ni,nij,nj->n',v,Q,v);t=np.clip(p,lo,hi)
 low=np.maximum(0,np.sqrt(np.maximum(0,C+A*(t-p)**2))-hi*r*qnorm)
 M=[]
 for k in range(5):
  h=np.maximum(low,np.sqrt(k));M.append(h**k*np.exp(-h*h/2))
 G=[M[0],M[1],M[2]+M[0],M[3]+3*M[1],M[4]+6*M[2]+3*M[0]];z=hi*qnorm
 D=[G[0],G[1]*z,G[2]*z**2+3*G[1]*z,G[3]*z**3+9*G[2]*z*z+12*G[1]*z,G[4]*z**4+18*G[3]*z**3+75*G[2]*z*z+60*G[1]*z]
 A=np.array([np.sum(dt0*alpha*q) for q in D]);a,b,c,d=A[1:];bell=np.array([1,a,b+a*a,c+3*a*b+a**3,d+4*a*c+3*b*b+6*a*a*b+a**4])
 # Exact source decomposition E=S0(1-T)+integral T sum alpha_i(S_i-S0).
 S0=(source.max(0)+source.min(0))/2;R=np.stack([np.sum((dt0*alpha*q)[:,:,None]*abs(source-S0),axis=(0,1)) for q in D]);H=np.max(abs(S0)*bell[4]+sum(comb(4,k)*R[k]*bell[4-k] for k in range(5)))
 return float(H),float(Smax*A[0])
NX=257;NY=8;xs=np.linspace(-.43,.43,NX);ys=np.linspace(.43,-.43,NY);X,Y=np.meshgrid(xs,ys);v=forward+X[...,None]*right+Y[...,None]*up;v=v.reshape(-1,3);v/=np.linalg.norm(v,axis=1)[:,None];P=spinor(v);ZZ=np.concatenate([1j*np.einsum('ij,pj->pi',herm(O),P),P],axis=1);DD,ff=decode(ZZ);OO=ff+(DD@O)[:,None]*DD
start=perf_counter();A,p,a=coeff(DD,OO);ref=np.array([Tree(*z).evaluate(1e-9)[0] for z in zip(A,p,a)]).reshape(NY,NX,3);ref_time=perf_counter()-start
# Actual optical derivative evolution vs independent scalar ODE finite differences.
inds=np.unique(np.r_[np.argsort(ref.max(2).ravel())[-3:],NY//2*NX+NX//2,0]);jetrows=[]
for idx in inds:
 iy,ix=divmod(int(idx),NX);x=xs[ix];y=ys[iy];J=jet(x,y);h0=2e-5;f0=scalar(x,y);fm=scalar(x-h0,y);fp=scalar(x+h0,y);f1=(fp-fm)/(2*h0);f2=(fp-2*f0+fm)/h0**2
 jetrows.append(dict(x=float(x),y=float(y),value_error=float(np.max(abs(J[0]-f0))),first_error=float(np.max(abs(J[1]-f1))),second_error=float(np.max(abs(J[2]-f2))),first_norm=float(np.max(abs(J[1]))),second_norm=float(np.max(abs(J[2])))))
@lru_cache(None)
def weights(length):
 ix=np.round(np.linspace(0,length-1,4)).astype(int);t=np.arange(length,dtype=float);w=np.ones((length,4));prod=np.ones(length)
 for k in range(4):
  prod*=t-ix[k]
  for j in range(4):
   if k!=j:w[:,k]*=(t-ix[j])/(ix[k]-ix[j])
 return ix,w,float(np.max(abs(prod)))*(xs[1]-xs[0])**4/24,float(np.max(np.sum(abs(w),axis=1)))
results={}
for tol in [1e-3,1e-5]:
 start=perf_counter();out=np.zeros_like(ref);bounds=np.zeros(ref.shape[:2]);kind=np.zeros(ref.shape[:2],int);cache={};tiles=0;sample_tol=tol/8
 def sample(i,j):
  if (i,j) not in cache:
   k=j*NX+i;e,b,_=Tree(A[k],p[k],a[k]).evaluate(sample_tol);assert b<=sample_tol;cache[i,j]=e
  return cache[i,j]
 def visit(i0,i1,j):
  global tiles
  tiles+=1;length=i1-i0+1
  if length>=5:
   H,B=envelope(xs[i0],xs[i1],ys[j]);
   if B<=tol:bounds[j,i0:i1+1]=B;kind[j,i0:i1+1]=1;return
   ix,w,rem,leb=weights(length);err=H*rem+leb*sample_tol
   if err<=tol:
    out[j,i0:i1+1]=w@np.array([sample(i0+k,j) for k in ix]);bounds[j,i0:i1+1]=err;kind[j,i0:i1+1]=2;return
   mid=(i0+i1)//2;visit(i0,mid,j);visit(mid+1,i1,j);return
  for i in range(i0,i1+1):out[j,i]=sample(i,j);bounds[j,i]=sample_tol
 for j in range(NY):visit(0,NX-1,j)
 elapsed=perf_counter()-start;err=np.max(abs(out-ref),axis=2);viol=int(np.sum(err>bounds+1e-9+1e-12));assert not viol
 results[str(tol)]=dict(seconds=elapsed,solves=len(cache),zero_pixels=int((kind==1).sum()),cubic_pixels=int((kind==2).sum()),cubic_nonzero_reference_pixels=int(((kind==2)&(ref.max(2)>tol)).sum()),tiles=tiles,max_error=float(err.max()),violations=viol)
 start=perf_counter();plain=np.array([Tree(*z).evaluate(sample_tol)[0] for z in zip(A,p,a)]);results[str(tol)]['direct_same_sample_tol_seconds']=perf_counter()-start
 if tol==1e-5:
  for name,img in [('reference',ref),('bundle',out)]:Image.fromarray(np.uint8(np.clip(img,0,1)**.65*255+.5)).resize((771,384),Image.Resampling.NEAREST).save(ROOT/(name+'.png'))
# Exact constant-source control illustrates foreground suppression of curvature at x=0.
controls=[]
for tau0 in [.7,4,12]:
 exact=-tau0*np.exp(-tau0);naive=2*tau0+3*tau0*tau0;controls.append(dict(tau=tau0,center_curvature=exact,m12_majorant=naive,ratio=naive/abs(exact)))
result=dict(grid=[NX,NY],exact_product_rule_assertions=checks,reference_seconds=ref_time,jet_comparisons=jetrows,bundle=results,constant_color_controls=controls)
(ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
