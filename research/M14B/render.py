"""M14 fidelity experiment. Native null-twistor camera + Gaussian emission.
Run: python render.py --size 160 --frames 8 then run vtk_compare.py for the optional VTK comparator.
No project imports. Source parameters are retained; GIF is a preview only.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import argparse, json
from pathlib import Path
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad
from PIL import Image
ROOT=Path(__file__).resolve().parent

def herm(x):
    a,b,c=np.moveaxis(x,-1,0); h=np.empty(x.shape[:-1]+(2,2),complex)
    h[...,0,0]=c; h[...,1,1]=-c; h[...,0,1]=a-1j*b; h[...,1,0]=a+1j*b
    return h

def spinor(d):
    x,y,z=d.T; p=np.empty((len(d),2),complex); m=z>=0
    p[m,0]=np.sqrt((1+z[m])/2);p[m,1]=(x[m]+1j*y[m])/(2*p[m,0]);p[~m,1]=np.sqrt((1-z[~m])/2);p[~m,0]=(x[~m]-1j*y[~m])/(2*p[~m,1]);return p

def direction(p):
    a,b=p.T; n=abs(a)**2+abs(b)**2
    return np.stack([2*np.real(a.conj()*b),2*np.imag(a.conj()*b),abs(a)**2-abs(b)**2],axis=1)/n[:,None]

def encode(o,p):
    return np.c_[1j*np.einsum('ij,pj->pi',herm(o),p),p]

def decode(z):
    # Normalize homogeneous scale before quadratic operations; arbitrary nonzero rescaling is allowed within representable range.
    z=z/np.max(np.abs(z),axis=1)[:,None]; om,p=z[:,:2],z[:,2:];a,b=p.T;n=abs(a)**2+abs(b)**2
    if np.any(n==0): raise ValueError('pi=0')
    d=direction(p); c=a*om[:,1]-b*om[:,0]; f=np.stack([-1j*(a*a-b*b),a*a+b*b,2j*a*b],1)
    foot=-(c.real[:,None]*f.real+c.imag[:,None]*f.imag)/n[:,None]**2
    return d,foot

def scene():
    # Original M8 two radii and spinor convention; all centers on z=0 for exact initial chart family.
    n=48; th=np.arange(n)*2*np.pi/n; r=np.where(np.arange(n)%2==0,.43,.66);u=r*np.exp(1j*th)
    p=np.c_[np.ones(n),u/(1j*(1+np.sqrt(1-r*r)))]; axes=direction(p); c=np.c_[u.real,u.imag,np.zeros(n)]
    # One twistor per source axis and separate continuous Gaussian cross section/longitudinal profile.
    z=np.c_[1j*np.einsum('nij,nj->ni',herm(c),p),p]
    width=.038; length=.62
    q=np.eye(3)[None]/width**2+(1/length**2-1/width**2)*axes[:,:,None]*axes[:,None,:]
    w=np.where((np.arange(n)%2==0)[:,None],[.04,.85,1.],[1.,.53,.055])*.11
    # Deliberately asymmetric weights so the orbit is not rotationally degenerate.
    w*= (0.62+0.31*np.cos(th-.37)+0.07*np.sin(3*th+.2))[:,None]
    return c,q,w,z,axes

def camera(i,frames,size):
    angle=2*np.pi*i/frames; o=np.array([4.42*np.cos(angle),4.42*np.sin(angle),1.85]); f=-o/np.linalg.norm(o);r=np.cross(f,[0,0,1]);r/=np.linalg.norm(r);u=np.cross(r,f)
    # pixel centers, exact pinhole chart; vertical field matches VTK ViewAngle.
    p=((np.arange(size)+.5)*2/size-1)*.43;xx,yy=np.meshgrid(p,p[::-1]);d=f+xx[...,None]*r+yy[...,None]*u;d=d.reshape(-1,3);d/=np.linalg.norm(d,axis=1)[:,None]
    return o,u,d

def integrate(d,o,c,q,w):
    out=np.zeros((len(d),3)); tau=np.zeros((len(d),len(c)))
    for k,(cc,qq,ww) in enumerate(zip(c,q,w)):
        delta=o-cc; A=np.sum((d@qq)*d,axis=1); B=np.sum((d@qq)*delta,axis=1); v=delta-(B/A)[:,None]*d; perp=np.sum((v@qq)*v,axis=1)
        val=np.sqrt(np.pi/(2*A))*np.exp(-perp/2)*erfc(B/np.sqrt(2*A)); tau[:,k]=val;out+=val[:,None]*ww
    return out,tau

def oracle(o,d,c,q,w):
    # Independent integrand in spatial coordinates, direct quadrature, no evaluated analytic antiderivative.
    out=np.zeros(3)
    for cc,qq,ww in zip(c,q,w):
        delta=o-cc; peak=-(d@qq@delta)/(d@qq@d); sd=1/np.sqrt(d@qq@d)
        cuts=sorted(set([0.,*[max(0.,peak+k*sd) for k in (-12,-4,0,4,12)]]))
        def f(t):
            v=delta+t*d;return np.exp(-.5*(v@qq@v))
        val=sum(quad(f,a,b,epsabs=1e-13,epsrel=1e-11)[0] for a,b in zip(cuts,cuts[1:]+[np.inf]));out+=val*ww
    return out

def display(a,size):
    return np.uint8(np.clip(1-np.exp(-13*np.maximum(a,0)),0,1).reshape(size,size,3)**.65*255+.5)

def gif(frames,path):
    imgs=[Image.fromarray(f) for f in frames];imgs[0].save(path,save_all=True,append_images=imgs[1:],duration=150,loop=0,disposal=2)

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--size',type=int,default=160);pa.add_argument('--frames',type=int,default=8);pa.add_argument('--out',type=Path,default=ROOT/'output');args=pa.parse_args();size=args.size;frames=args.frames;out=args.out;out.mkdir(parents=True,exist_ok=True)
    c,q,w,sz,axes=scene();np.savez_compressed(out/'scene.npz',centers=c,precision=q,emission_weights=w,source_twistors=sz,axes=axes)
    imgs=[];cartimgs=[];records=[];rng=np.random.default_rng(14)
    for i in range(frames):
        o,up,d=camera(i,frames,size);p=spinor(d);z=encode(o,p);dr,foot=decode(z);start=d@o;orig=foot+start[:,None]*dr
        im,integrals=integrate(dr,orig,c,q,w);ref,_=integrate(d,np.broadcast_to(o,d.shape),c,q,w)
        # Restore the same spatial start after homogeneous gauge change.
        lam=np.exp(rng.uniform(-20,20,len(z))+1j*rng.uniform(-np.pi,np.pi,len(z)));ds,fs=decode(z*lam[:,None]);gauge=np.max(abs(fs-foot));
        # Full spacetime null incidence, at t=1, using X= tI+spatial Hermitian.
        pi=z[:,2:];res=z[:,:2]-1j*np.einsum('pij,pj->pi',herm(o+dr)-np.eye(2),pi)
        # Convention omega=i(X_spatial-t I) pi, so ray advanced by d and t together.
        quaderr=0.; indices=np.unique(np.r_[np.argmax(im.max(1)),rng.choice(len(d),3,replace=False)])
        for k in indices: quaderr=max(quaderr,float(np.max(abs(oracle(o,d[k],c,q,w)-im[k]))))
        np.savez_compressed(out/f'frame_{i:03}.npz',Z=z,start=start,camera_origin=o,camera_up=up,radiance=im.reshape(size,size,3),cartesian_radiance=ref.reshape(size,size,3),source_line_integrals=integrals.reshape(size,size,len(c)))
        a,b=display(im,size),display(ref,size);imgs.append(a);cartimgs.append(b)
        rec=dict(frame=i,cartesian_error=float(np.max(abs(im-ref))),quadrature_error=quaderr,direction_error=float(np.max(abs(dr-d))),origin_error=float(np.max(abs(orig-o))),gauge_foot_error=float(gauge),gauge_direction_error=float(np.max(abs(ds-dr))),incidence_error=float(np.max(abs(res))),rgb_different=int(np.count_nonzero(a!=b)),max_radiance=float(im.max()))
        assert max(rec[k] for k in ['cartesian_error','quadrature_error','direction_error','origin_error','gauge_foot_error','gauge_direction_error','incidence_error'])<1e-10,rec
        records.append(rec);print(rec,flush=True)
    gif(imgs,out/'twistor.gif');gif(cartimgs,out/'cartesian.gif');Image.fromarray(imgs[0]).save(out/'twistor_frame.png');Image.fromarray(cartimgs[0]).save(out/'cartesian_frame.png')
    (out/'results.json').write_text(json.dumps(dict(size=size,frames=frames,records=records,model='additive continuous Gaussian half-ray',scene_sources=len(c)),indent=2)+'\n')
if __name__=='__main__':main()
