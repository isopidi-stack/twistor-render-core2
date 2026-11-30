import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['LP_NUM_THREADS']='4'
from pathlib import Path
import json,numpy as np
from PIL import Image
from extended import cam,savegif
from render import scene,display
from vtk_compare import field,context,setup,capture
ROOT=Path(__file__).resolve().parent

def main():
    c,q,w,*_=scene();records=[];size=384;frames=48;gain=8.
    for grid,step,indices in [(201,.015,list(range(0,48,4))),(321,.0075,[0,12,24,36])]:
        vol,h,extent=field(c,q,w,grid);r,win=context(size);out=ROOT/f'vtk_{grid}';out.mkdir(exist_ok=True);imgs=[]
        for i in indices:
            o,up,_,_=cam(i,frames,size);channels=[]
            for k in range(3):
                v=setup(r,vol[...,k],h,extent,step,gain);im=capture(r,win,o,up);channels.append(im[...,0]);r.RemoveVolume(v)
            raw=np.stack(channels,axis=-1);linear=raw.astype(float)/(255*gain);ref=np.load(ROOT/'orbit'/f'radiance_{i:03}.npy');rgb=display(linear,size);imgs.append(rgb);Image.fromarray(rgb).save(out/f'{i:03}.png');np.save(out/f'raw_{i:03}.npy',raw);rec=dict(grid=grid,step=step,frame=i,max_abs=float(np.max(abs(linear-ref))),rmse=float(np.sqrt(np.mean((linear-ref)**2))),clipped=int(np.count_nonzero(raw==255)));records.append(rec);print(rec,flush=True)
        win.Finalize();savegif(imgs,out/'vtk.gif',duration=280 if grid==201 else 840)
        (ROOT/'vtk_results.json').write_text(json.dumps(records,indent=2)+'\n')
if __name__=='__main__':main()
