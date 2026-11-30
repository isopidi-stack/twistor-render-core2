import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json,mpmath as mp
from pathlib import Path
from extended import cam,boost,transform
from render import encode,spinor,herm,decode
ROOT=Path(__file__).resolve().parent

def relative(a,b):return float(np.max(np.linalg.norm(a-b,axis=-1)/np.maximum(np.linalg.norm(b,axis=-1),1e-300)))
def projerr(a,b):
    a=a/np.linalg.norm(a,axis=1)[:,None];b=b/np.linalg.norm(b,axis=1)[:,None];phase=np.sum(a.conj()*b,axis=1);return float(np.max(np.linalg.norm(a* (phase/abs(phase))[:,None]-b,axis=1)))

def run(size):
    o,up,d,r=cam(7,48,size);z=encode(o,spinor(d));n=np.array([0.,0.,1.]);records=[];J=np.block([[np.zeros((2,2)),np.eye(2)],[np.eye(2),np.zeros((2,2))]])
    for eta in [.01,.5,2.,5.,10.,15.,20.]:
        A,B=boost(n,eta);Ai,Bi=boost(n,-eta);M=np.block([[A,np.zeros((2,2))],[np.zeros((2,2)),B]]);zt=transform(z,A,B);back=transform(zt,Ai,Bi);dr,foot=decode(zt)
        co,si=np.cosh(eta),np.sinh(eta);factor=co-si*d[:,2];expected=d.copy();expected[:,:2]/=factor[:,None];expected[:,2]=(co*d[:,2]-si)/factor
        # stable independent four-vector formula: light cone components exp(±eta)*(1∓dz)
        pp=np.exp(-eta)*(1+d[:,2]);mm=np.exp(eta)*(1-d[:,2]);t=(pp+mm)/2;stable=d.copy();stable[:,:2]/=t[:,None];stable[:,2]=(pp-mm)/(pp+mm)
        X=herm(o);Xt=A@X@A.conj().T;tp=-np.trace(Xt).real/2;op=np.array([Xt[0,1].real,-Xt[0,1].imag,(Xt[0,0]-Xt[1,1]).real/2]);p=zt[:,2:];om=zt[:,:2];inc=relative(om,1j*(p@Xt.T));adv=relative(om,1j*np.einsum('pij,pj->pi',herm(op+dr)-(tp+1)*np.eye(2),p));null=float(np.max(abs(np.sum(om.conj()*p,axis=1).real)/np.sum(abs(zt)**2,axis=1)))
        rec=dict(size=size,rays=len(d),eta=eta,beta=float(np.tanh(eta)),metric_error=float(np.max(abs(M.conj().T@J@M-J))),det_error=float(abs(np.linalg.det(A)-1)),incidence_relative=inc,advanced_incidence_relative=adv,null_relative=null,aberration_error=float(np.max(abs(dr-stable))),naive_aberration_error=float(np.max(abs(dr-expected))),roundtrip_projective=projerr(back,z),roundtrip_components=relative(back,z),spatial_start_error=float(np.max(abs(foot+(dr@op)[:,None]*dr-op))))
        records.append(rec);print(rec,flush=True)
    return records

def high():
    mp.mp.dps=100;o,_,d,_=cam(7,48,3);z=encode(o,spinor(d));rec=[]
    for eta in (20,50,100,200):
        k=mp.exp(mp.mpf(eta)/2);weights=[k,1/k,1/k,k];err=mp.mpf(0);direction_err=mp.mpf(0)
        for row in z:
            a=[mp.mpc(float(v.real),float(v.imag)) for v in row];b=[v*w for v,w in zip(a,weights)];back=[v/w for v,w in zip(b,weights)];err=max(err,max(abs(v-w) for v,w in zip(a,back)))
            p,q=a[2:];N=abs(p)**2+abs(q)**2;dz=(abs(p)**2-abs(q)**2)/N;dx=2*mp.re(mp.conj(p)*q)/N;dy=2*mp.im(mp.conj(p)*q)/N
            pp=mp.exp(-eta)*(1+dz);mm=mp.exp(eta)*(1-dz);T=(pp+mm)/2;u,v=b[2:];D=abs(u)**2+abs(v)**2;got=[2*mp.re(mp.conj(u)*v)/D,2*mp.im(mp.conj(u)*v)/D,(abs(u)**2-abs(v)**2)/D];expect=[dx/T,dy/T,(pp-mm)/(pp+mm)];direction_err=max(direction_err,max(abs(x-y) for x,y in zip(got,expect)))
        rec.append(dict(eta=eta,digits=100,rays=len(z),roundtrip_abs=mp.nstr(err,8),aberration_abs=mp.nstr(direction_err,8)))
    return rec
if __name__=='__main__':
    out=dict(records=run(32)+run(384),high_precision=high(),convention='X=H(x)-tI; Xprime=A X A^dagger; pi prime=A^-dagger pi; z-axis boost; metric J off-diagonal identity. Normalized incidence and roundtrip are distinct from absolute transformed start reconstruction.')
    (ROOT/'lorentz_results.json').write_text(json.dumps(out,indent=2)+'\n')
