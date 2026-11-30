import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, mpmath as mp, sympy as sp, json, argparse
from pathlib import Path
from PIL import Image
R=Path(__file__).resolve().parent
U=np.array([[3,-4],[4,3]],complex)/5
X=np.diag([1.,2.]); colors=np.array([[.06,.8,1.],[1.,.48,.035],[.45,.13,1.]])
scales=10.**(-np.arange(19))
centers=np.array([s*(.60+.10*k)*np.exp(1j*(2*np.pi*k/3+.37*l)) for l,s in enumerate(scales) for k in range(3)])
widths=np.repeat(scales*.092,3); weights=np.tile(colors,(19,1))
def params(i,frames):
    e=18*i/max(1,frames-1); s=10.**(-e); return e,s,.35*np.sin(i*.29),s*(.09*np.sin(i*.31)+.06j*np.cos(i*.23))
def grid(n,s,roll,offset):
    x=(2*np.arange(n)+1-n)/n; return (x[None,:]+1j*x[::-1,None])*s*np.exp(1j*roll)+offset
def z_of(zeta):
    p=np.stack([np.ones_like(zeta),zeta],-1)@U.T
    return np.concatenate([1j*(p@X.T),p],-1)
def obs(zeta):
    den=1+abs(zeta)**2; im=np.zeros(zeta.shape+(3,))
    for c,w,col in zip(centers,widths,weights):
        k=np.exp(-.5*abs((zeta-c)/w)**2/(den*(1+abs(c)**2)))
        im+=k[...,None]*col
    return im
def flat(zeta):
    p=z_of(zeta)[...,2:]; im=np.zeros(zeta.shape+(3,));den=np.sum(abs(p)**2,axis=-1)
    for c,w,col in zip(centers,widths,weights):
        q=z_of(np.asarray(c))[2:];det=p[...,0]*q[1]-p[...,1]*q[0]
        k=np.exp(-.5*abs(det/w)**2/(den*np.sum(abs(q)**2)))
        im+=k[...,None]*col
    return im
def display(im):return np.uint8(np.clip(1-np.exp(-1.6*im),0,1)**.72*255+.5)
def mc(z):return mp.mpc(float(np.real(z)),float(np.imag(z)))
def mp_oracle(zeta):
    z=mc(zeta);p=((3-4*z)/5,(4+3*z)/5);den=sum(abs(x)**2 for x in p);out=[mp.mpf(0)]*3
    for c,w,col in zip(centers,widths,weights):
        c=mc(c);q=((3-4*c)/5,(4+3*c)/5);D=p[0]*q[1]-p[1]*q[0]
        g=mp.exp(-abs(D)**2/(2*mp.mpf(float(w))**2*den*sum(abs(x)**2 for x in q)))
        for j in range(3):out[j]+=g*mp.mpf(float(col[j]))
    return np.array([float(x) for x in out])
def exact_tests():
    I=sp.I; eye=sp.eye(2);zero=sp.zeros(2); J=zero.row_join(eye).col_join(eye.row_join(zero)); K=sp.diag(1,0)
    M=eye.row_join(zero).col_join((I*K).row_join(eye)); Mi=M.inv(); L=(I*sp.diag(1,2)).col_join(eye); Lp=M*L
    assert M.conjugate().T*J*M==J and M.det()==1 and Lp.conjugate().T*J*Lp==zero
    assert Lp[2:,:].det()==0 and Lp.rank()==2 and Mi*Lp==L
    count=0
    for a in range(-2,3):
      for b in range(-2,3):
       for c in range(-2,3):
        for d in range(-2,3):
         p=sp.Matrix([a+I*b,c+I*d]);
         if p==sp.zeros(2,1):continue
         assert (Mi*(Lp*p)-L*p).applyfunc(sp.expand)==sp.zeros(4,1);count+=1
    zp=Lp*sp.Matrix([1,0]);assert zp[2:,:]==sp.zeros(2,1) and zp!=sp.zeros(4,1)
    return dict(exact_inverse_rays=count,metric_preserved=True,event_plane_rank=Lp.rank(),finite_chart_determinant=str(Lp[2:,:].det()),boundary_ray=[str(v) for v in zp],inverse_event_exact=True)
def boost_tests():
    rng=np.random.default_rng(15);out=[]
    for n in [1024,147456]:
      p=rng.normal(size=(n,2))+1j*rng.normal(size=(n,2));p/=np.linalg.norm(p,axis=1)[:,None]
      for eta in [1,10,20,40,80,100]:
        d=np.exp(np.array([-eta/2,eta/2])); f=p*d; back=f/d
        glob=f@U.T; flatback=(glob@U.conj())/d
        rel=lambda x:float(np.max(np.linalg.norm(x-p,axis=1)))
        out.append(dict(n=n,eta=eta,structured_roundtrip=rel(back),flattened_roundtrip=rel(flatback)))
    return out
def main():
    pa=argparse.ArgumentParser();pa.add_argument('--size',type=int,default=384);pa.add_argument('--frames',type=int,default=48);pa.add_argument('--out',type=Path,default=R/'output');a=pa.parse_args();o=a.out;o.mkdir(exist_ok=True,parents=True);(o/'radiance').mkdir(exist_ok=True);(o/'png').mkdir(exist_ok=True)
    mp.mp.dps=100;records=[];imgs=[]
    np.savez(o/'scene.npz',centers=centers,widths=widths,weights=weights,frame=U,event=X,scales=scales)
    for i in range(a.frames):
        e,s,roll,off=params(i,a.frames);z=grid(a.size,s,roll,off);im=obs(z);rgb=display(im);imgs.append(Image.fromarray(rgb));imgs[-1].save(o/'png'/f'{i:03}.png');np.save(o/'radiance'/f'{i:03}.npy',im)
        rec=dict(frame=i,exponent=e,scale=s,roll=roll,offset=[off.real,off.imag],max=float(im.max()))
        if i in [0,a.frames//2,a.frames-1]:
            fl=flat(z);rec['flattened_max_error']=float(np.max(abs(fl-im)));rec['mp_max_error']=max(float(np.max(abs(mp_oracle(z[y,x])-im[y,x]))) for y,x in [(a.size//2,a.size//2),(a.size//3,a.size//3),(a.size//4,3*a.size//4),(a.size//2,a.size//5)])
        records.append(rec);print('frame',i,flush=True)
    imgs[0].save(o/'zoom.gif',save_all=True,append_images=imgs[1:],duration=110,loop=0,disposal=2)
    hi=[]
    for e in [0,9,18]:
        z=grid(768,10.**(-e),.25,0j);im=obs(z);Image.fromarray(display(im)).save(o/f'high_{e}.png');np.save(o/f'high_{e}.npy',im)
        zs=grid(256,10.**(-e),.25,0j);small=obs(zs);fl=flat(zs);Image.fromarray(display(fl)).save(o/f'flat_{e}.png');Image.fromarray(display(small)).save(o/f'local_{e}.png');hi.append(dict(exponent=e,shared_ray_max_error=float(np.max(abs(small-im[1::3,1::3]))),flattened_max_error=float(np.max(abs(fl-small)))))
    rng=np.random.default_rng(152);z=grid(32,.7,.3,.1j);Z=z_of(z);p=Z[...,2:];lam=np.exp(rng.uniform(-50,50,z.shape)+1j*rng.uniform(-np.pi,np.pi,z.shape));Zg=Z*lam[...,None];p0=Zg[...,2:]/lam[...,None];gauge=float(np.max(abs(p0-p)));inc=float(np.max(abs(Z[...,:2]-1j*(p@X.T))))
    assert np.array_equal(np.load(o/'radiance'/'000.npy'),obs(grid(a.size,*params(0,a.frames)[1:])))
    result=dict(size=a.size,frames=a.frames,records=records,high=hi,exact=exact_tests(),boosts=boost_tests(),gauge_recovery=gauge,incidence=inc,frame0_reload_bitwise=True,source_count=len(centers))
    (o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
if __name__=='__main__':main()
