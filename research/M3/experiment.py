import numpy as np, math, time, json
from fractions import Fraction as F
from pathlib import Path
from PIL import Image
from scipy.special import comb
P=Path(__file__).parent
# Exact Gaussian-rational complex arithmetic via pairs.
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a): return (a[0],-a[1])
def pw(a,n):
 r=(F(1),F(0))
 for _ in range(n):r=mul(r,a)
 return r

def mode(z,m,n):return mul(pw(z,m),pw(conj(z),n))
checks=0
for s in [F(-2),F(0),F(1,3),F(2)]:
 q=(F(1),-s)
 for x in range(-2,3):
  for y in range(-2,3):
   z=(F(x,7),F(y,7))
   for m in range(7):
    for n in range(7-m):
     assert mode(mul(q,z),m,n)==mul(mode(q,m,n),mode(z,m,n));checks+=1
# Exact finite Robinson bundle at z=0 on sheet w=i sqrt(1-r^2), b=1.
# spinor zeta=(x+iy)/(i(1+sqrt(1-r^2))); direction transverse=-i*u, kz=sqrt(1-r^2).
# At plane z=s, actual coordinate v=u(1-i*s/sqrt(1-r^2)).
rows=[]
for r in [0.5,0.25,0.125,0.0625,0.03125,0.015625]:
 err=r*(1/math.sqrt(1-r*r)-1)
 rows.append(dict(radius=r,error=err,error_over_r3=err/r**3))
# deterministic two color weighted finite bundle
rng=np.random.default_rng(30); N=4096; S=1.; rad=.25; sig=.45
r=rad*np.sqrt(rng.random(N)); theta=rng.uniform(0,2*np.pi,N); u=r*np.exp(1j*theta)
weights=np.stack([(.5+.45*np.cos(3*theta)),(.5+.45*np.sin(5*theta))],1)/N
q=1-1j*S; v=q*u; actual=u*(1-1j*S/np.sqrt(1-r*r))
# independent spinor reconstruction, including incidence along exact finite lines
zeta=u/(1j*(1+np.sqrt(1-r*r))); dxy=2*zeta/(1+abs(zeta)**2); dz=(1-abs(zeta)**2)/(1+abs(zeta)**2)
assert np.max(abs(u+S*dxy/dz-actual))<1e-14
# independent Hermitian incidence: pi=(1,zeta), X(t)=t I + spatial matrix; event t=s/dz
pi=np.stack([np.ones(N),zeta],1); omega=1j*np.stack([np.conj(u)*zeta,u],1); t=S/dz
omega2=1j*np.stack([(t+S)+np.conj(actual)*zeta,actual+(t-S)*zeta],1)
# Convention: kernel of null displacement uses opposite spinor for d=(2Re zeta,2Im zeta,...).
# Use kernel spinor (-conj(zeta),1) instead, reconstruct independently.
pi=np.stack([-np.conj(zeta),np.ones(N)],1)
def incidence(x,z,t):return 1j*np.stack([(t+z)*pi[:,0]+np.conj(x)*pi[:,1],x*pi[:,0]+(t-z)*pi[:,1]],1)
inc=float(np.max(abs(incidence(actual,S,t)-incidence(u,0,0))))
assert inc<1e-14
axis=np.linspace(-.6,.6,96); X,Y=np.meshgrid(axis,axis); p=(X+1j*Y).ravel()
def direct(z):return np.concatenate([np.exp(-abs(a[:,None]-z[None,:])**2/(2*sig**2))@weights for a in np.array_split(p,48)])
# Gaussian Taylor in squared distance. Complex binomial expansion (p-z)^k(conj(p)-conj(z))^k.
# Moments of source bundle transported via q^m conj(q)^n. Coefficients are computed using binomial factors.
K=18
start=time.perf_counter(); moments=np.array([[np.sum(weights*(u**m*np.conj(u)**n)[:,None],axis=0) for n in range(K+1)] for m in range(K+1)]); build=time.perf_counter()-start
# Transform moments and collect polynomial coefficients for observer p^a conj(p)^b.
def collective():
 C=np.zeros((K+1,K+1,2),complex)
 for k in range(K+1):
  factor=(-1/(2*sig**2))**k/math.factorial(k)
  for m in range(k+1):
   for n in range(k+1):
    C[k-m,k-n]+=factor*math.comb(k,m)*math.comb(k,n)*(-1)**(m+n)*q**m*np.conj(q)**n*moments[m,n]
 powers=p[:,None]**np.arange(K+1)
 return np.einsum('pa,abc,pb->pc',powers,C,powers.conj(),optimize=True).real

def timed(fn):
 fn(); ts=[]
 for _ in range(3):
  t=time.perf_counter(); a=fn();ts.append(time.perf_counter()-t)
 return a,float(np.median(ts))
a,ta=timed(lambda:direct(actual)); b,tb=timed(lambda:direct(v)); c,tc=timed(collective)
# real-arithmetic analytic bounds, no directed rounding. Gaussian globally Lipschitz e^-1/2/sigma.
T=(max(abs(p))+abs(q)*rad)**2/(2*sig**2); tail=T**(K+1)/math.factorial(K+1)*weights.sum(0)
geom=(math.exp(-.5)/sig)*np.sum(weights*abs(actual-v)[:,None],axis=0)
polyerr=np.max(abs(b-c),axis=0); geoerr=np.max(abs(a-b),axis=0)
assert np.all(polyerr<=tail+1e-12);assert np.all(geoerr<=geom+1e-12)
for name,img in [('finite_reference',a),('linear_reference',b),('dual_harmonic',c)]:
 rgb=np.stack([img[:,1],.75*img[:,0]+.4*img[:,1],img[:,0]],1); Image.fromarray(np.uint8(np.clip(rgb*1.8,0,1)*255).reshape(96,96,3)).resize((384,384),Image.Resampling.NEAREST).save(P/(name+'.png'))
err=abs(a-c).max(1).reshape(96,96); Image.fromarray(np.uint8(err/err.max()*255)).resize((384,384)).save(P/'error_map.png')
result=dict(exact_mode_checks=checks,finite_ray_incidence_residual=inc,radius_sweep=rows,N=N,pixels=len(p),degree=K,build_seconds=build,finite_seconds=ta,linear_seconds=tb,collective_seconds=tc,polynomial_error=polyerr.tolist(),geometry_error=geoerr.tolist(),taylor_bound=tail.tolist(),geometry_bound=geom.tolist(),total_error=np.max(abs(a-c),axis=0).tolist(),max_T=T)
(P/'results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
