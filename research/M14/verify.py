"""Reopen preserved artifacts; recompute radiance and check selected rays at 80 digits."""
import argparse,json
from pathlib import Path
import numpy as np
import mpmath as mp
from PIL import Image,ImageSequence
from render import decode,integrate,direction,herm,camera,display
ROOT=Path(__file__).resolve().parent

def high_precision(z,ell,c,q,w):
    mp.mp.dps=80
    zz=[mp.mpc(float(x.real),float(x.imag)) for x in z];o0,o1,a,b=zz;n=abs(a)**2+abs(b)**2
    d=mp.matrix([2*mp.re(mp.conj(a)*b)/n,2*mp.im(mp.conj(a)*b)/n,(abs(a)**2-abs(b)**2)/n]);f=[-1j*(a*a-b*b),a*a+b*b,2j*a*b];k=a*o1-b*o0
    foot=mp.matrix([-(mp.re(k)*mp.re(x)+mp.im(k)*mp.im(x))/n**2 for x in f]);o=foot+mp.mpf(float(ell))*d
    out=mp.matrix([0,0,0])
    for cc,qq,ww in zip(c,q,w):
        delta=o-mp.matrix([mp.mpf(float(x)) for x in cc]);Q=mp.matrix([[mp.mpf(float(x)) for x in row] for row in qq]);A=(d.T*Q*d)[0];B=(d.T*Q*delta)[0];v=delta-B/A*d;C=(v.T*Q*v)[0];val=mp.sqrt(mp.pi/(2*A))*mp.exp(-C/2)*mp.erfc(B/mp.sqrt(2*A));out+=val*mp.matrix([mp.mpf(float(x)) for x in ww])
    return np.array([float(x) for x in out])

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=ROOT/'output');a=p.parse_args();out=a.out;res=json.loads((out/'results.json').read_text());s=np.load(out/'scene.npz');c,q,w,sz,ax=[s[k] for k in ('centers','precision','emission_weights','source_twistors','axes')];ds,fs=decode(sz)
    source_axis_error=float(np.max(abs(ds-ax)));source_foot_error=float(np.max(abs(fs-(c-np.sum(c*ds,axis=1)[:,None]*ds))))
    # SU(2) subgroup acting on both twistor spinors, same as simultaneous spatial rotation.
    t=.73;U=np.array([[np.cos(t/2),-np.sin(t/2)],[np.sin(t/2),np.cos(t/2)]],complex);zz=np.c_[sz[:,:2]@U.T,sz[:,2:]@U.T];dr,fr=decode(zz)
    R=np.array([[np.cos(t),0,np.sin(t)],[0,1,0],[-np.sin(t),0,np.cos(t)]])
    rotation_axis_error=float(np.max(abs(dr-ds@R.T)));rotation_foot_error=float(np.max(abs(fr-fs@R.T)))
    # Verify SU(2) action on the Hermitian form with off-diagonal identity in the incidence convention.
    M=np.zeros((4,4),complex);M[:2,:2]=M[2:,2:]=U;J=np.fliplr(np.eye(2));J=np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])
    metric_error=float(np.max(abs(M.conj().T@J@M-J)))
    checks=[];rng=np.random.default_rng(511)
    for i in range(res['frames']):
        with np.load(out/f'frame_{i:03}.npz') as d:
            z=d['Z'];start=d['start'];im=d['radiance'];iv=d['source_line_integrals'];dr,foot=decode(z);orig=foot+start[:,None]*dr;again,iv2=integrate(dr,orig,c,q,w)
            vals=iv.reshape(-1,len(c))@w;flat=im.reshape(-1,3);idx=[int(np.argmax(flat.max(1))),int(rng.integers(len(flat)))];mp_error=max(float(np.max(abs(high_precision(z[k],start[k],c,q,w)-flat[k]))) for k in idx)
            checks.append(dict(frame=i,radiance_bitwise_equal=bool(np.array_equal(again.reshape(im.shape),im)),line_integrals_bitwise_equal=bool(np.array_equal(iv2.reshape(iv.shape),iv)),stored_contribution_reconstruction_error=float(np.max(abs(vals-flat))),mp80_error=mp_error))
    gifs=[]
    for name in ('twistor.gif','cartesian.gif','vtk.gif'):
        im=Image.open(out/name);gifs.append(dict(name=name,frames=im.n_frames,size=im.size))
    v=dict(source_axis_error=source_axis_error,source_foot_error=source_foot_error,su2_axis_error=rotation_axis_error,su2_foot_error=rotation_foot_error,su22_metric_subgroup_error=metric_error,frames=checks,gifs=gifs,mp_reference_scope='80-digit analytic integral of stored binary64 twistor, longitudinal start, scene coefficients; not independent integral formula or certified rounding')
    assert max(source_axis_error,source_foot_error,rotation_axis_error,rotation_foot_error,metric_error)<1e-12
    assert all(k['radiance_bitwise_equal'] and k['line_integrals_bitwise_equal'] and k['mp80_error']<1e-12 for k in checks)
    assert all(g['frames']==res['frames'] for g in gifs)
    (out/'verification.json').write_text(json.dumps(v,indent=2)+'\n');print(json.dumps(v,indent=2))
if __name__=='__main__':main()
