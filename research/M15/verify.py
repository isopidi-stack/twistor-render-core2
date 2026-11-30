"""Additional fidelity checks using stored source geometry and rendered arrays."""
from experiment import *
mp.mp.dps=100
O=R/'output'; data=np.load(O/'scene.npz'); assert np.array_equal(data['centers'],centers)
r=json.loads((O/'results.json').read_text()); out={}; checks=[]
for i in [0,24,47]:
    im=np.load(O/'radiance'/f'{i:03}.npy'); z=grid(r['size'],*params(i,r['frames'])[1:]); pts=[np.unravel_index(np.argmax(im[...,k]),im.shape[:2]) for k in range(3)]
    errors=[float(np.max(abs(mp_oracle(z[y,x])-im[y,x]))) for y,x in pts]
    checks.append(dict(frame=i,bright_mp_max_error=max(errors)))
# Full CP3 eigenframe action, not just pi. Test actual finite incidence at a transformed event in eigenframe.
rng=np.random.default_rng(1501); boosts=[]
for n in [1024,147456]:
    pi=rng.normal(size=(n,2))+1j*rng.normal(size=(n,2));pi/=np.linalg.norm(pi,axis=1)[:,None]
    # event in eigenframe X=diag(1,2), so omega=iX pi
    om=1j*pi*np.array([1.,2.]); Z=np.c_[om,pi]
    for eta in [1,10,20,40,80,100]:
        a=np.exp(np.array([eta/2,-eta/2])); d=np.r_[a,1/a]; F=Z*d
        back=F/d; glob=np.c_[F[:,:2]@U.T,F[:,2:]@U.T]; flat=np.c_[glob[:,:2]@U.conj(),glob[:,2:]@U.conj()]/d
        xp=np.array([1.,2.])*a*a; pred=1j*F[:,2:]*xp; rel=np.max(abs(F[:,:2]-pred)/np.maximum(abs(F[:,:2]),np.finfo(float).tiny))
        boosts.append(dict(n=n,eta=eta,full_structured_max_abs=float(np.max(abs(back-Z))),full_flattened_max_abs=float(np.max(abs(flat-Z))),incidence_componentwise_relative=float(rel)))
# exact reciprocal chart test of the same spinor, then all-four coordinate projective chart pivot.
I=sp.I; count=0
for a in range(-2,3):
 for b in range(-2,3):
  z=a+I*b
  if z==0: continue
  p=sp.Matrix([1,z]); q=sp.Matrix([1/z,1]); assert (p-z*q).applyfunc(sp.simplify)==sp.zeros(2,1);count+=1
# chart-independent gauge ratio tested directly on full stored camera twistors in moderate local chart.
z=grid(32,.7,.3,.1j);Z=z_of(z);P=Z[...,2:];lam=np.exp(rng.uniform(-50,50,z.shape)+1j*rng.uniform(-np.pi,np.pi,z.shape)); Q=(Z*lam[...,None])[...,2:]; C=z_of(np.asarray(.3+.2j))[2:]
def chord(p,c):return abs(p[...,0]*c[1]-p[...,1]*c[0])**2/(np.sum(abs(p)**2,axis=-1)*np.sum(abs(c)**2))
# max gauge discrepancy of actual angular observable, not only division by known lambda.
gauge=float(np.max(abs(chord(P,C)-chord(Q,C*(-3+4j)))))
# At deepest zoom count duplicate global complex128 spinors and compare local chart count.
z=grid(256,1e-18,.25,0j); p=z_of(z)[...,2:].reshape(-1,2);out.update(bright_checks=checks,full_twistor_boosts=boosts,exact_reciprocal_charts=count,chordal_gauge_error=gauge,deep_local_unique=int(np.unique(z).size),deep_flat_unique=int(np.unique(p,axis=0).shape[0]))
(O/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
