import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import argparse,json,time
from pathlib import Path
import numpy as np
from PIL import Image
from render import scene,spinor,encode,decode,integrate,display,herm
ROOT=Path(__file__).resolve().parent

def cam(i,n,size,kind='orbit'):
    a=2*np.pi*i/n; elev=np.radians(15+33*np.sin(a)); roll=np.radians(24*np.sin(2*a+.2)); distance=4.79+.30*np.cos(2*a)
    if kind=='boost': a=.6;elev=.35;roll=0;distance=4.79
    o=distance*np.array([np.cos(elev)*np.cos(a),np.cos(elev)*np.sin(a),np.sin(elev)]); f=-o/np.linalg.norm(o);r=np.cross(f,[0.,0.,1.]);r/=np.linalg.norm(r);u=np.cross(r,f);r,u=np.cos(roll)*r+np.sin(roll)*u,-np.sin(roll)*r+np.cos(roll)*u
    p=((np.arange(size)+.5)*2/size-1)*.43;xx,yy=np.meshgrid(p,p[::-1]);d=f+xx[...,None]*r+yy[...,None]*u;d=d.reshape(-1,3);d/=np.linalg.norm(d,axis=1)[:,None]
    return o,u,d,r

def boost(n,eta):
    A=np.cosh(eta/2)*np.eye(2)+np.sinh(eta/2)*herm(n);B=np.linalg.inv(A).conj().T
    return A,B

def transform(z,A,B): return np.c_[z[:,:2]@A.T,z[:,2:]@B.T]

def frame(i,n,size,kind='orbit'):
    c,q,w,_,_=scene();o,up,d,r=cam(i,n,size,kind);z=encode(o,spinor(d));eta=0.
    if kind=='boost':
        eta=.40*np.sin(2*np.pi*i/n);A,B=boost(r,-eta);z=transform(z,A,B)
        d=decode(z)[0];z=encode(o,spinor(d))
    dr,foot=decode(z);orig=foot+(d@o)[:,None]*dr
    out=np.empty((len(d),3));ref=np.empty_like(out)
    for j in range(0,len(d),16384):
        sl=slice(j,j+16384);out[sl]=integrate(dr[sl],orig[sl],c,q,w)[0];ref[sl]=integrate(d[sl],np.broadcast_to(o,d[sl].shape),c,q,w)[0]
    a=display(out,size);b=display(ref,size)
    rec=dict(frame=i,size=size,eta=eta,origin=o.tolist(),up=up.tolist(),right=r.tolist(),max_radiance=float(out.max()),direction_error=float(np.max(abs(dr-d))),origin_error=float(np.max(abs(orig-o))),error=float(np.max(abs(out-ref))),rgb_diff=int(np.count_nonzero(a!=b)))
    return out.reshape(size,size,3),a,b,rec

def savegif(imgs,path,duration=70):
    sample=np.concatenate([im[::4,::4] for im in imgs],axis=0);palette=Image.fromarray(sample).quantize(colors=256,method=Image.Quantize.MEDIANCUT)
    p=[Image.fromarray(im).quantize(palette=palette,dither=Image.Dither.NONE) for im in imgs];p[0].save(path,save_all=True,append_images=p[1:],duration=duration,loop=0,disposal=2,optimize=False)
    with Image.open(path) as f:return f.n_frames

def main():
    p=argparse.ArgumentParser();p.add_argument('--size',type=int,default=384);p.add_argument('--frames',type=int,default=48);p.add_argument('--kind',choices=['orbit','boost'],default='orbit');p.add_argument('--out',type=Path,default=ROOT/'output');p.add_argument('--stills',action='store_true');a=p.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True);(out/'png').mkdir(exist_ok=True)
    c,q,w,z,axes=scene();np.savez(out/'scene.npz',centers=c,precision=q,emission_weights=w,source_twistors=z,axes=axes)
    imgs=[];refs=[];records=[];start=time.perf_counter()
    for i in range(a.frames):
        rad,im,ref,rec=frame(i,a.frames,a.size,a.kind);np.save(out/f'radiance_{i:03}.npy',rad);Image.fromarray(im).save(out/'png'/f'{i:03}.png');imgs.append(im);refs.append(ref);records.append(rec);print(json.dumps(rec),flush=True)
    if not a.stills:count=savegif(imgs,out/'twistor.gif');rc=savegif(refs,out/'cartesian.gif')
    else:count=rc=0
    (out/'results.json').write_text(json.dumps(dict(kind=a.kind,size=a.size,frames=a.frames,gif_frames=count,cartesian_gif_frames=rc,records=records,elapsed=time.perf_counter()-start),indent=2)+'\n')
if __name__=='__main__': main()
