"""Training-only decoded RGB-D export; no installs or project mutation.
Run with an interpreter already containing lzfse and NumPy.
python export_rgbd.py CAPTURE.r3d --plan
python export_rgbd.py CAPTURE.r3d --output mug_nn05_training.zip
"""
import argparse,hashlib,io,json,os,tempfile,zipfile
from pathlib import Path
TRAIN=[771,1127,1288,1499,1689];TARGET=[1351,1004]
EXPECTED='0741b33fafcc0d2819724e974f0285b2fc466355ab5f5240fbd61e7d7fd96468'
def digest(b):return hashlib.sha256(b).hexdigest()
def filehash(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for v in iter(lambda:f.read(1<<20),b''):h.update(v)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('capture',type=Path);p.add_argument('--plan',action='store_true');p.add_argument('--output',type=Path);a=p.parse_args();src=a.capture;assert src.is_file();source_hash=filehash(src)
 if EXPECTED and source_hash!=EXPECTED:raise ValueError('capture SHA256 mismatch')
 if not a.plan and not a.output:p.error('provide --plan or --output')
 with zipfile.ZipFile(src) as z:
  info=z.infolist();names=[v.filename for v in info];assert len(names)==len(set(names));raw=z.read('metadata');m=json.loads(raw)
  assert (m['dw'],m['dh'],m['w'],m['h'])==(192,256,720,960)
  plan={'capture_sha256':source_hash,'metadata_sha256':digest(raw),'capture_bytes':src.stat().st_size,'train':TRAIN,'target_pose_only':TARGET,'native_depth_width':m['dw'],'native_depth_height':m['dh'],'rgb_width':m['w'],'rgb_height':m['h'],'camera_convention':'xyzw camera-to-world; right/up/back; positive axial depth along -z; mapping must be independently qualified','uncertainty':'PHYSICAL_BOUNDS_UNKNOWN','frames':{str(k):{'pose':m['poses'][k],'intrinsics_fx_fy_cx_cy':m['perFrameIntrinsicCoeffs'][k],'timestamp_seconds':m['frameTimestamps'][k]} for k in TRAIN+TARGET}}
  if a.plan:print(json.dumps(plan,indent=2));return
  import lzfse
  import numpy as np
  import importlib.metadata as md
  if a.output.exists():raise FileExistsError(a.output)
  a.output.parent.mkdir(parents=True,exist_ok=True)
  entries={};report={'decoder_version':md.version('lzfse'),'numpy_version':np.__version__,'frames':{},'scope':'training only; target pose metadata only; no calibration certification'}
  for k in TRAIN:
   d=z.read(f'rgbd/{k}.depth');c=z.read(f'rgbd/{k}.conf');rgb=z.read(f'rgbd/{k}.jpg');depth=lzfse.decompress(d);conf=lzfse.decompress(c)
   if len(depth)!=192*256*4 or len(conf)!=192*256:raise ValueError(f'unexpected decoded sizes for {k}')
   D=np.frombuffer(depth,dtype='<f4').reshape(256,192);C=np.frombuffer(conf,dtype='u1').reshape(256,192)
   if not set(np.unique(C).tolist())<= {0,1,2}:raise ValueError(f'unexpected confidence for {k}')
   for name,arr,original in [('depth',D,depth),('confidence',C,conf)]:
    buf=io.BytesIO();np.save(buf,arr,allow_pickle=False);v=buf.getvalue();assert np.load(io.BytesIO(v),allow_pickle=False).tobytes()==original;entries[f'frame_{k:04d}_{name}.npy']=v
   entries[f'frame_{k:04d}.jpg']=rgb;entries[f'original/frame_{k:04d}.depth']=d;entries[f'original/frame_{k:04d}.conf']=c
   report['frames'][str(k)]={'depth_compressed_sha256':digest(d),'conf_compressed_sha256':digest(c),'rgb_sha256':digest(rgb),'depth_decoded_sha256':digest(depth),'confidence_decoded_sha256':digest(conf),'finite_positive_depths':int((np.isfinite(D)&(D>0)).sum()),'confidence_counts':{str(v):int((C==v).sum()) for v in [0,1,2]}}
  entries['camera_plan.json']=(json.dumps(plan,indent=2,sort_keys=True)+'\n').encode();entries['decode_report.json']=(json.dumps(report,indent=2,sort_keys=True)+'\n').encode();entries['SHA256SUMS.txt']=''.join(f'{digest(v)}  {k}\n' for k,v in sorted(entries.items())).encode()
  # Exclusive creation, temporary file and readback before final publication.
  fd,tmp=tempfile.mkstemp(suffix='.zip',dir=a.output.parent);os.close(fd)
  try:
   with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED) as w:
    for k,v in sorted(entries.items()):w.writestr(k,v)
   with zipfile.ZipFile(tmp) as w:
    assert w.testzip() is None and set(w.namelist())==set(entries)
    assert all(w.read(k)==v for k,v in entries.items())
   with a.output.open('xb') as dst,open(tmp,'rb') as inp:
    for b in iter(lambda:inp.read(1<<20),b''):dst.write(b)
   print(f'{a.output}  SHA256 {filehash(a.output)}')
  finally:os.unlink(tmp)
if __name__=='__main__':main()
