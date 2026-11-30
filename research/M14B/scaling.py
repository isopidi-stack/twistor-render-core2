import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np,json
from pathlib import Path
from PIL import Image
from extended import cam,frame,transform,boost
from render import encode,decode,spinor,scene,herm,integrate
from lorentz import projerr,relative
R=Path(__file__).resolve().parent

def main():
    small,im,_,r=frame(0,48,128);np.save(R/'small_radiance.npy',small);Image.fromarray(im).save(R/'small.png');mid=np.load(R/'orbit/radiance_000.npy');hi=np.load(R/'high/radiance_000.npy');common=mid[1::3,1::3];avg=hi.reshape(384,2,384,2,3).mean(axis=(1,3));
    # stable z-axis diagonal matrix; preserve small singular value directly, instead of cosh-sinh subtraction.
    records=[]
    for size in [32,384]:
        o,_,d,_=cam(7,48,size);z=encode(o,spinor(d))
        for eta in [.01,.5,2.,5.,10.,15.,20.,50.,100.]:
            k=np.exp(eta/2);A=np.diag([k,1/k]);B=np.diag([1/k,k]);zt=transform(z,A,B);back=transform(zt,B,A);p=zt[:,2:];n=np.sum(abs(p)**2,axis=1);dd=np.stack([2*np.real(p[:,0].conj()*p[:,1]),2*np.imag(p[:,0].conj()*p[:,1]),abs(p[:,0])**2-abs(p[:,1])**2],1)/n[:,None];pp=np.exp(-eta)*(1+d[:,2]);mm=np.exp(eta)*(1-d[:,2]);t=(pp+mm)/2;expect=np.c_[d[:,:2]/t[:,None],(pp-mm)/(pp+mm)];records.append(dict(size=size,eta=eta,roundtrip_projective=projerr(back,z),roundtrip_components=relative(back,z),aberration_error=float(np.max(abs(dd-expect)))))
    # Exact input file custody + repeat one entire native frame from persisted scene parameters and deterministic chart.
    s=np.load(R/'orbit/scene.npz');assert all(np.array_equal(s[k],v) for k,v in zip(['centers','precision','emission_weights','source_twistors','axes'],scene()));o,_,d,_=cam(0,48,384);z=encode(o,spinor(d));dr,foot=decode(z);orig=foot+(d@o)[:,None]*dr;re=np.empty_like(d)
    for j in range(0,len(d),16384):
        sl=slice(j,j+16384);re[sl]=integrate(dr[sl],orig[sl],s['centers'],s['precision'],s['emission_weights'])[0]
    np.savez_compressed(R/'native_ray_sample.npz',Z=z[::97],start=(d@o)[::97],origin=o,radiance=re[::97]);
    result=dict(small=r,nested_128_vs_384_max=float(np.max(abs(small-common))),high_2x2_average_vs_384_center_max=float(np.max(abs(avg-mid))),high_2x2_average_vs_384_center_rmse=float(np.sqrt(np.mean((avg-mid)**2))),reconstruction_bitwise=bool(np.array_equal(re.reshape(mid.shape),mid)),reconstruction_max=float(np.max(abs(re.reshape(mid.shape)-mid))),stable_diagonal_boosts=records)
    (R/'scaling_results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:v for k,v in result.items() if k!='stable_diagonal_boosts'}),flush=True)
if __name__=='__main__':main()
