import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, mpmath as mp, sympy as sp, json,itertools
from pathlib import Path
from PIL import Image
O=Path(__file__).resolve().parent/'output'; O.mkdir(exist_ok=True)
C=.5+.3j; S=1+abs(C)**2; COL=np.array([[.06,.8,1.],[1.,.48,.035],[.45,.13,1.]])
BASE=np.array([-.47-.21j,.43-.17j,.04+.49j])
def recenter(d): return d/(S+C.conjugate()*d)
def grid(n,s):
 x=(2*np.arange(n)+1-n)/n;return s*(x[None,:]+1j*x[::-1,None])
def obs(d,s,flat=False):
 width=.10*s/S;z=C+d if flat else recenter(d);cs=C+s*BASE if flat else recenter(s*BASE);out=np.zeros(d.shape+(3,))
 for q,col in zip(cs,COL):
  ratio=abs((z-q)/width)/np.sqrt((1+abs(z)**2)*(1+abs(q)**2));out+=np.exp(-.5*ratio**2)[...,None]*col
 return out
def rgb(a):return np.uint8(np.clip(1-np.exp(-1.6*a),0,1)**.72*255+.5)
def mpc(z):return mp.mpc(float(z.real),float(z.imag))
def oracle(d,s):
 c=mpc(C);z=c+mpc(d);width=mp.mpf(float(.10*s/S));out=[mp.mpf(0)]*3
 for b,col in zip(BASE,COL):
  q=c+mpc(s*b);D=abs(z-q)/mp.sqrt((1+abs(z)**2)*(1+abs(q)**2));g=mp.exp(-mp.mpf('.5')*(D/width)**2)
  for j in range(3):out[j]+=g*mp.mpf(float(col[j]))
 return np.array([float(x) for x in out])
def pivot(z):
 z=np.asarray(z,dtype=complex)
 if not np.all(np.isfinite(z)):raise ValueError('nonfinite')
 s=max(np.max(abs(z.real)),np.max(abs(z.imag)))
 if s==0:raise ValueError('zero')
 q=z.real/s+1j*(z.imag/s);k=int(np.argmax(abs(q)));return k,q/q[k]
def chord(p,q):
 _,p=pivot(p);_,q=pivot(q);return abs(p[0]*q[1]-p[1]*q[0])/np.sqrt(np.vdot(p,p).real*np.vdot(q,q).real)
PAIRS=list(itertools.combinations(range(4),2))
def plane_chart(L):
 ds=[abs(np.linalg.det(L[list(p)])) for p in PAIRS];rows=PAIRS[int(np.argmax(ds))]
 if max(ds)==0:raise ValueError('rank not established')
 return rows,np.linalg.solve(L[list(rows)].T,L.T).T
def main():
 mp.mp.dps=100;result={};frames=[];records=[]
 for i in range(48):
  e=18*i/47;s=10**(-e);d=grid(384,s);a=obs(d,s);b=obs(d,s,True);frames.append(Image.fromarray(np.concatenate([rgb(a),rgb(b)],axis=1)));records.append(dict(exponent=e,flat_error=float(np.max(abs(a-b)))))
 frames[0].save(O/'off_origin.gif',save_all=True,append_images=frames[1:],duration=100,loop=0,disposal=2);result['animation_frames']=Image.open(O/'off_origin.gif').n_frames;result['zoom_records']=records;tests=[]
 for e in [0,9,15,18]:
  s=10.**(-e);d=grid(768,s);a=obs(d,s);b=obs(d,s,True);small=obs(grid(256,s),s);pts=[np.unravel_index(np.argmax(a[...,k]),a.shape[:2]) for k in range(3)]+[(384,384),(256,512)];err=max(float(np.max(abs(oracle(d[y,x],s)-a[y,x]))) for y,x in pts)
  np.savez_compressed(O/f'linear_{e}.npz',structured=a,flat=b);Image.fromarray(rgb(a)).save(O/f'atlas_{e}.png');Image.fromarray(rgb(b)).save(O/f'flat_{e}.png');tests.append(dict(exponent=e,mp_error=err,flat_error=float(np.max(abs(a-b))),common_ray_error=float(np.max(abs(small-a[1::3,1::3]))),local_unique=int(np.unique(d).size),flat_unique=int(np.unique(C+d).size)))
 result['off_origin']=tests;result['extreme_charts']=[]
 for z in [0j,1+0j,1+1j,1e155+2e155j,1e300+1e300j,1e308+1e308j]:
  k,q=pivot([1,z]);ref=abs(mpc(z))/mp.sqrt(1+abs(mpc(z))**2);val=chord([1,z],[1,0]);assert np.isfinite(q).all() and abs(q).max()<=1+1e-15;result['extreme_charts'].append(dict(z=[z.real,z.imag],pivot=k,coordinate=[[v.real,v.imag] for v in q],chord_error=float(abs(mp.mpf(val)-ref))))
 ps=[]
 for t in [0,.9,.999999999999,1.,1.000000000001,1.1,2.]:
  L=np.vstack([1j*np.diag([1.,2.]),np.diag([1-t,1.])]);Q,_=np.linalg.qr(L);rows,A=plane_chart(Q);R,_=np.linalg.qr(A);ps.append(dict(t=t,pivot=list(rows),finite_det=1-t,orthogonality=float(np.max(abs(Q.conj().T@Q-np.eye(2)))),projector_error=float(np.max(abs(Q@Q.conj().T-R@R.conj().T))),chart_condition=float(np.linalg.cond(Q[list(rows)]))))
 result['plane_boundary']=ps; rng=np.random.default_rng(1601);B=np.array([[3.,-4.],[4.,3.]])/5;out=[]
 for n in [1024,147456]:
  p=rng.normal(size=(n,2))+1j*rng.normal(size=(n,2));p/=np.linalg.norm(p,axis=1)[:,None]
  for eta in [1,20,40,80,100]:
   d=np.exp(np.array([eta/2,-eta/2]));q=p*d;flat=q@B.T;back=(flat@B)/d;out.append(dict(n=n,eta=eta,retained=float(np.max(abs(q/d-p))),flattened=float(np.max(abs(back-p)))))
 H=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2);d=np.exp([50.,-50.]);local=d[:,None]*H;flat=B@local;L=np.vstack([np.zeros((2,2)),flat]);Q,R=np.linalg.qr(L);result['boosts']=out;result['qr_negative']=dict(flat_columns_equal=bool(np.array_equal(flat[:,0],flat[:,1])),flat_det=float(np.linalg.det(flat)),local_det=float(np.linalg.det(local)),qr_orthogonality=float(np.max(abs(Q.T@Q-np.eye(2)))),qr_r_diagonal=np.diag(R).tolist());result['doppler']=[]
 for eta in [-2.,.2,2.,20.]:
  for p in [np.array([1.,0.]),np.array([0.,1.]),np.array([.6,.8])]:
   A=np.exp(np.array([eta/2,-eta/2]));q=p/A;ell=np.array([-p[1],p[0]]);ellp=A*ell;ratio=np.dot(q,q)/np.dot(p,p);energy=np.dot(ellp,ellp)/np.dot(ell,ell);result['doppler'].append(dict(eta=eta,pi=p.tolist(),norm_ratio=ratio,energy_ratio=energy,relative_error=abs(ratio/energy-1)))
 (O/'results.json').write_text(json.dumps(result,indent=2)+'\n');np.savez(O/'scene.npz',center=C,base=BASE,colors=COL,width_factor=.10/S)
if __name__=='__main__':main()
