import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import math as m, random, json
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.integrate import quad
from PIL import Image, ImageDraw
ROOT=Path(__file__).resolve().parent
mp.mp.dps=420

def ls(x):
 x=abs(x)
 return -m.inf if x==0 else m.log(m.sinh(x)) if x<20 else x-m.log(2)+m.log1p(-m.exp(-2*x))
def lg(x):return m.log(x) if x else -m.inf
def rot(x,y):
 r=m.hypot(x,y)
 if r==0:return np.eye(2)
 if x>=0:c=m.sqrt((1+x/r)/2);s=y/(2*r*c)
 else:s=m.copysign(m.sqrt((1-x/r)/2),y);c=abs(y)/(2*r*abs(s))
 return np.array([[c,-s],[s,c]])
def P(p):return np.diag([np.exp(1j*p),np.exp(-1j*p)])
def compose(a,b,c,s,p,q,U,V):
 lc,lS=lg(c),lg(s)
 h=.5*float(np.logaddexp(2*(lc+ls((a+b)/2)),2*(lS+ls((a-b)/2))))
 e=0 if h==-m.inf else 2*(m.asinh(m.exp(h)) if h<350 else h+m.log(2))
 pl,pr=(0,q) if c==0 else ((p,0) if s==0 else ((p-q)/2,(p+q)/2))
 if h==-m.inf:L=np.array([[c,-s],[s,c]]);R=np.eye(2)
 else:
  f=2*lc+ls(a+b);g=2*lS+ls(a-b);yl=m.log(2)+lc+lS+ls(a);yr=m.log(2)+lc+lS+ls(b);scale=max(f,g,yl,yr)
  F,G,Y,Z=[m.exp(v-scale) for v in [f,g,yl,yr]];sgn=1 if b>=a else -1
  L=rot(F+sgn*G,Y);R=rot(F-sgn*G,-Z)
 return U@P(pl)@L,e,V@P(-pr)@R

def su(a,b):return mp.matrix([[a,-mp.conj(b)],[b,mp.conj(a)]])
def outer(rng):
 q=[mp.mpf(rng.uniform(-1,1)) for _ in range(4)];n=mp.sqrt(sum(x*x for x in q));return su(mp.mpc(q[0],q[1])/n,mp.mpc(q[2],q[3])/n)
def npmat(A):return np.array([[complex(A[i,j]) for j in range(A.cols)] for i in range(A.rows)])
def mpmat(A):return mp.matrix([[mp.mpc(float(z.real),float(z.imag)) for z in row] for row in A])
def D(e):return mp.diag([mp.exp(e/2),mp.exp(-e/2)])
def norm(A):return mp.sqrt(sum(abs(z)**2 for z in A))
def st(x):return mp.nstr(x,12)
def cartan():
 rng=random.Random(162);cases=[]
 for a in [0,1e-12,20,100,300]:
  for b in [a,max(0,a-1),a/2]:
   for c in ['0','1e-130','1e-18','5e-10','0.3','1']:cases.append((a,b,c,'c'))
 for a,b in [(0,0),(20,0),(0,20),(300,300),(300,299.999999999999),(1000,1000)]:
  for s in ['0','1e-18','0.3']:cases.append((a,b,s,'s'))
 for _ in range(60):cases.append((rng.uniform(0,300),rng.uniform(0,300),str(rng.random()),'c'))
 out=[]
 for a,b,t,which in cases:
  x=mp.mpf(t);c,s=(x,mp.sqrt(1-x*x)) if which=='c' else (mp.sqrt(1-x*x),x)
  p,q=[rng.uniform(-m.pi,m.pi) for _ in range(2)];U,V=outer(rng),outer(rng)
  W=su(c*mp.exp(1j*mp.mpf(p)),s*mp.exp(1j*mp.mpf(q)))
  ref=U*D(mp.mpf(b))*W*D(mp.mpf(a))*V.H
  L,e,R=compose(a,b,float(c),float(s),p,q,npmat(U),npmat(V));L,R=mpmat(L),mpmat(R)
  rec=L*D(mp.mpf(e))*R.H
  eta=mp.acosh(max(mp.mpf(1),norm(ref)**2/2))
  if eta<mp.mpf('1e-190'):eta=mp.mpf(0)
  row=dict(a=a,b=b,small=t,which=which,eta=e,eta_error=st(abs(eta-e)),relative_matrix_error=st(norm(rec-ref)/norm(ref)))
  # Direct inverse/polar from a separate high precision dense oracle; omit for 2000 rapidity.
  if a+b<700:
   polar=(ref+(ref.H)**-1)/mp.sqrt(norm(ref)**2+2)
   row.update(inverse_sensitive_error=st(norm(ref**-1*rec-mp.eye(2))),polar_error=st(norm(L*R.H-polar)))
  if eta>mp.mpf('1e-30'):
   for key,F,H in [('left',L,ref*ref.H),('right',R,ref.H*ref)]:
    row[key+'_projector_error']=st(norm(F[:,0]*F[:,0].H-(H-mp.exp(-eta)*mp.eye(2))/(2*mp.sinh(eta))))
  out.append(row)
 keys=['eta_error','relative_matrix_error','inverse_sensitive_error','polar_error','left_projector_error','right_projector_error']
 maxima={k:st(max(mp.mpf(x[k]) for x in out if k in x)) for k in keys}
 return dict(cases=len(out),digits=mp.mp.dps,maxima=maxima,well_separated_frame_maxima={k:st(max(mp.mpf(x[k]) for x in out if k in x and x['eta']>1e-6)) for k in keys[-2:]},details=out)

def intrinsic():
 I=sp.I;J=sp.zeros(4);J[:2,2:]=sp.eye(2);J[2:,:2]=sp.eye(2)
 X=sp.diag(1,2);K=sp.diag(1,0);L=(I*X).col_join(sp.eye(2));Z,Y=L[:,0],L[:,1];S=sp.Matrix([1,2,1,1]);T=sp.Matrix([2,1,1,2])
 def sq(z,s):
  p=(z.H*J*s)[0];return sp.simplify(p*sp.conjugate(p))
 def cross(z,y,s,t):return sp.cancel(sq(z,s)*sq(y,t)/(sq(z,t)*sq(y,s)))
 def profile(z,s):return sp.cancel(sq(z,s)/((z.H*z)[0]*(s.H*s)[0]))
 base=cross(Z,Y,S,T)
 for i in range(-20,21):
  M=sp.eye(4);M[2:,:2]=I*sp.Rational(i,10)*K
  assert M.H*J*M==J and M.det()==1 and (M*L).rank()==2
  assert cross(M*Z,M*Y,M*S,M*T)==base
  assert cross((2+I)*M*Z,3*M*Y,4*M*S,(1-2*I)*M*T)==base
 M=sp.eye(4);M[2:,:2]=I*K
 return dict(path_positions=41,cross_ratio=str(base),raw_ratio=str(sq(Z,S)/sq(Z,T)),rescaled_raw_ratio=str(sq(Z,2*S)/sq(Z,T)),norm_profile_before=str(profile(Z,S)),norm_profile_after=str(profile(M*Z,M*S)),boundary_twistor=str(M*Z),event_rank=(M*L).rank())

def radiance():
 rng=np.random.default_rng(16);out=[];pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]);eps=np.array([[0,1],[-1,0]])
 for eta in [0,.01,.4,2,5]:
  for _ in range(12):
   n=rng.normal(size=3);n/=np.linalg.norm(n);p=rng.normal(size=2)+1j*rng.normal(size=2);p/=np.linalg.norm(p)
   A=np.cosh(eta/2)*np.eye(2)+np.sinh(eta/2)*np.einsum('i,ijk->jk',n,pauli);o=np.linalg.solve(A.conj().T,p);d=float(np.vdot(o,o).real)
   l=eps@p.conj();v=np.array([np.vdot(l,Q@l).real for Q in pauli]);d4=np.cosh(eta)+np.sinh(eta)*np.dot(n,v)
   nr=1.3/d;alpha=.7/(1+nr**2);S=nr**2*np.exp(-nr);tau=alpha*m.sqrt(2*m.pi)*m.erf(3/m.sqrt(2));obs=d**3*S*(-m.expm1(-tau))
   def j(x):
    foreground=alpha*m.sqrt(m.pi/2)*(m.erf(3/m.sqrt(2))-m.erf(x/d/m.sqrt(2)))
    return d**2*alpha*S*np.exp(-.5*(x/d)**2-foreground)
   tau2=quad(lambda x:alpha/d*np.exp(-.5*(x/d)**2),-3*d,3*d,epsabs=1e-12)[0];obs2=quad(j,-3*d,3*d,epsabs=1e-12)[0]
   out.append([abs(d-d4)/d,abs(tau-tau2),abs(obs-obs2)/max(abs(obs),1e-300)])
 return dict(cases=len(out),max_relative_doppler_error=max(x[0] for x in out),max_optical_depth_error=max(x[1] for x in out),max_relative_spectral_error=max(x[2] for x in out))

def render():
 N=512;xy=np.linspace(-1.6,1.6,N);zeta=xy[None,:]+1j*xy[:,None];p=np.stack([np.ones_like(zeta),zeta],axis=-1);Z=np.concatenate([1j*(p@np.diag([1.,2.])),p],axis=-1);Y=np.array([0,2j,0,1]);J=np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]]);S=np.array([1,2,1,1],complex);T=np.array([2,1,1,2],complex)
 def field(z,y,s,t):
  a=abs(z.conj()@J@s)**2*abs(y.conj()@J@t)**2;b=abs(z.conj()@J@t)**2*abs(y.conj()@J@s)**2
  assert np.all(a+b>0);return a/(a+b)
 ref=field(Z,Y,S,T);frames=[];errs=[]
 for t in np.linspace(0,2,49):
  M=np.eye(4,dtype=complex);M[2:,:2]=1j*t*np.diag([1.,0.]);f=field(Z@M.T,M@Y,M@S,M@T);errs.append(float(np.max(abs(ref-f))))
  rgb=np.stack([f,.6*(1-f)+.3*f,1-f],axis=-1);im=Image.fromarray(np.uint8(np.clip(rgb,0,1)*255));dr=ImageDraw.Draw(im);dr.rectangle((0,0,N,25),fill=(8,12,18));dr.text((8,7),f't={t:.5f} | finite chart det={1-t:+.5f}',fill='white');frames.append(im)
  if t==1:im.save(ROOT/'boundary.png')
 frames[0].save(ROOT/'conformal.gif',save_all=True,append_images=frames[1:],duration=100,loop=0);np.save(ROOT/'intrinsic_field.npy',ref)
 return dict(frames=len(frames),resolution=N,max_observation_error=max(errs),boundary_error=errs[24])
if __name__=='__main__':
 r=dict(cartan=cartan(),intrinsic=intrinsic(),radiance=radiance(),render=render());(ROOT/'results.json').write_text(json.dumps(r,indent=2));print(json.dumps({**r,'cartan':{k:v for k,v in r['cartan'].items() if k!='details'}},indent=2))
