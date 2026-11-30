"""Conventional VTK sampled volume comparator; separate from matched analytic reference."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import json, argparse
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from PIL import Image
from render import camera, display, gif
ROOT=Path(__file__).resolve().parent

def field(c,q,w,N):
    extent=3.; h=2*extent/(N-1); coord=np.linspace(-extent,extent,N);vol=np.zeros((N,N,N,3),np.float32)
    for cc,qq,ww in zip(c,q,w):
        radii=8*np.sqrt(np.diag(np.linalg.inv(qq))); ij=[np.where(abs(coord-cc[i])<=radii[i])[0] for i in range(3)]; ix,iy,iz=ij
        x=coord[ix][None,None,:]-cc[0]; y=coord[iy][None,:,None]-cc[1];z=coord[iz][:,None,None]-cc[2]
        e=qq[0,0]*x*x+qq[1,1]*y*y+qq[2,2]*z*z+2*(qq[0,1]*x*y+qq[0,2]*x*z+qq[1,2]*y*z)
        vol[np.ix_(iz,iy,ix)]+=np.exp(-.5*e)[...,None]*ww
    return vol,h,extent

def context(size):
    r=vtk.vtkRenderer();r.SetBackground(0,0,0);win=vtk.vtkRenderWindow();win.SetOffScreenRendering(1);win.SetMultiSamples(0);win.SetSize(size,size);win.AddRenderer(r);return r,win

def setup(r,vol,h,extent,step,linear_gain):
    N=vol.shape[0]; peak=float(vol.max()); image=vtk.vtkImageData();image.SetDimensions(N,N,N);image.SetOrigin(-extent,-extent,-extent);image.SetSpacing(h,h,h)
    image.GetPointData().SetScalars(numpy_to_vtk(np.ascontiguousarray(vol).ravel(),deep=True));m=vtk.vtkGPUVolumeRayCastMapper();m.SetInputData(image);m.SetBlendModeToAdditive();m.AutoAdjustSampleDistancesOff();m.SetSampleDistance(step);m.SetImageSampleDistance(1);m.SetUseJittering(False)
    prop=vtk.vtkVolumeProperty();prop.SetInterpolationTypeToLinear();prop.ShadeOff();col=vtk.vtkColorTransferFunction();col.AddRGBPoint(0,0,0,0);col.AddRGBPoint(peak,1,1,1);prop.SetColor(col)
    op=vtk.vtkPiecewiseFunction(); opacity=linear_gain*peak*step;assert 0<opacity<1;op.AddPoint(0,opacity);op.AddPoint(peak,opacity);prop.SetScalarOpacity(op);prop.SetScalarOpacityUnitDistance(step)
    v=vtk.vtkVolume();v.SetMapper(m);v.SetProperty(prop);r.AddVolume(v);return v

def capture(r,win,o,up):
    cam=r.GetActiveCamera();cam.SetPosition(*o);cam.SetFocalPoint(0,0,0);cam.SetViewUp(*up);cam.SetViewAngle(float(np.degrees(2*np.arctan(.43))));cam.SetClippingRange(.01,30);win.Render();f=vtk.vtkWindowToImageFilter();f.SetInput(win);f.ReadFrontBufferOff();f.Update();img=f.GetOutput();W,H,_=img.GetDimensions();return vtk_to_numpy(img.GetPointData().GetScalars()).reshape(H,W,3)[::-1].copy()

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--grid',type=int,default=201);pa.add_argument('--step',type=float,default=.015);pa.add_argument('--out',type=Path,default=ROOT/'output');a=pa.parse_args();out=a.out;res=json.loads((out/'results.json').read_text());size,frames=res['size'],res['frames'];s=np.load(out/'scene.npz');vol,h,extent=field(s['centers'],s['precision'],s['emission_weights'],a.grid);r,win=context(size);gain=8.
    # Calibration: constant density cube of side 1, center ray near normal, use odd image dimensions for exact center.
    cr,cw=context(65); slab=np.zeros((81,81,81),np.float32);slab[20:61,20:61,20:61]=.05;v=setup(cr,slab,.025,1.,a.step,gain);test=capture(cr,cw,np.array([0.,0.,4.]),np.array([0.,1.,0.]));cal=float(test[32,32,0]/255); expected=.05*1.025*gain;cw.Finalize();print('calibration',cal,expected,flush=True)
    imgs=[];errors=[];rawframes=[]
    for i in range(frames):
        o,up,_=camera(i,frames,size);channels=[]
        for k in range(3):
            v=setup(r,vol[...,k],h,extent,a.step,gain);im=capture(r,win,o,up);channels.append(im[...,0]);r.RemoveVolume(v)
        raw=np.stack(channels,axis=-1);linear=raw.astype(float)/(255*gain);ref=np.load(out/f'frame_{i:03}.npz')['radiance'];rgb=display(linear,size);imgs.append(rgb);rawframes.append(raw);errors.append(dict(frame=i,max_abs=float(np.max(abs(linear-ref))),rmse=float(np.sqrt(np.mean((linear-ref)**2))),peak=float(linear.max()),clipped=int(np.count_nonzero(raw==255))));print(errors[-1],flush=True)
    win.Finalize();gif(imgs,out/'vtk.gif');Image.fromarray(imgs[0]).save(out/'vtk_frame.png');np.savez_compressed(out/'vtk_raw.npz',framebuffer=np.array(rawframes));(out/'vtk_results.json').write_text(json.dumps(dict(version=vtk.vtkVersion.GetVTKVersion(),grid=a.grid,spacing=h,sample_distance=a.step,gain=gain,calibration_observed=cal,calibration_expected=expected,calibration_difference=cal-expected,records=errors,limitations='finite voxel domain and eight-sigma coordinate support; float32 grid, trilinear sampling, additive GPU mapper, 8-bit readback; calibration is a sanity check not a full transfer qualification'),indent=2)+'\n')
if __name__=='__main__':main()
