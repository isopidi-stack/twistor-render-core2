import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.special import ndtr
from pathlib import Path
from time import perf_counter
import json
from PIL import Image
ROOT=Path(__file__).parent
# Reuse M11 definitions without executing its experiment.
import ast
src=Path(__file__).with_name('m11_source.py').read_text(); tree=ast.parse(src)
# retain definitions and scene setup before its final benchmark
cut=next(i for i,x in enumerate(tree.body) if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='st' for t in x.targets))
exec(compile(ast.Module(body=tree.body[:cut],type_ignores=[]),'m11_source.py','exec'))
# For chart coordinate derivative, |d'|<=1, |d''|<=3 (normalization of affine vector of norm>=1).
# Gaussian gradient norm <= max_{r>=low} r exp(-r²/2), Hessian <= max (1+r²) exp(-r²/2).
# I'' <= Smax*(2*A2+3*A1²), where Ak integrates sum absolute density derivatives.
def curvature(x0,x1,y0,y1):
 xc=(xs[x0]+xs[x1])/2;yc=(ys[y0]+ys[y1])/2;rr=np.hypot((xs[x1]-xs[x0])/2,(ys[y1]-ys[y0])/2)
 dc=forward+xc*right+yc*up;dc/=np.linalg.norm(dc)
 A,p,_=coeff(dc[None],O[None]);A=A[0];p=p[0];v=O-centers+p[:,None]*dc;C=np.einsum('ni,nij,nj->n',v,Q,v)
 t=np.clip(p,l,h);low=np.maximum(0,np.sqrt(np.maximum(0,C+A*(t-p)**2))-h*rr*qnorm)
 g=np.maximum(1,low);G=g*np.exp(-g*g/2);H=(1+g*g)*np.exp(-g*g/2)
 a1=np.sum(dt*alpha*h*qnorm*G);a2=np.sum(dt*alpha*((h*qnorm)**2*H+3*h*qnorm*G))
 return float(Smax*(2*a2+3*a1*a1)),float(Smax*np.sum(dt*alpha*np.exp(-low*low/2)))
# Bilinear interpolation is a tensor product of degree-one local generators; no geometry tessellation.
A,p,a=coeff(DD,OO);start=perf_counter();ref=np.array([Tree(*v).evaluate(1e-9)[0] for v in zip(A,p,a)]).reshape(N,N,3);reference_time=perf_counter()-start
results={}
for tol in [1e-3,1e-5]:
 start=perf_counter();cache={};out=np.zeros_like(ref);bound=np.zeros((N,N));kinds=np.zeros((N,N),int);tiles=0
 def sample(x,y):
  if (x,y) not in cache:cache[x,y]=Tree(A[y*N+x],p[y*N+x],a[y*N+x]).evaluate(tol/4)[0]
  return cache[x,y]
 def visit(x0,x1,y0,y1):
  global tiles
  tiles+=1;X=x1-x0;Y=y1-y0
  if not X and not Y:out[y0,x0]=sample(x0,y0);bound[y0,x0]=tol/4;return
  H,B=curvature(x0,x1,y0,y1);err=H*((xs[x1]-xs[x0])**2+(ys[y1]-ys[y0])**2)/8
  if B<=tol:bound[y0:y1+1,x0:x1+1]=B;kinds[y0:y1+1,x0:x1+1]=1;return
  if err<=tol*.75 and (X>1 or Y>1):
   c00=sample(x0,y0);c10=sample(x1,y0);c01=sample(x0,y1);c11=sample(x1,y1)
   for y in range(y0,y1+1):
    for x in range(x0,x1+1):
     t=(x-x0)/max(X,1);u=(y-y0)/max(Y,1);out[y,x]=(1-u)*((1-t)*c00+t*c10)+u*((1-t)*c01+t*c11);bound[y,x]=err+tol/4;kinds[y,x]=2
   return
  if X>=Y and X:
   m=(x0+x1)//2;visit(x0,m,y0,y1);visit(m+1,x1,y0,y1)
  else:
   m=(y0+y1)//2;visit(x0,x1,y0,m);visit(x0,x1,m+1,y1)
 visit(0,N-1,0,N-1);e=np.max(abs(out-ref),axis=2);results[str(tol)]=dict(seconds=perf_counter()-start,solves=len(cache),zero=int((kinds==1).sum()),interpolated=int((kinds==2).sum()),tiles=tiles,max_error=float(e.max()),violations=int((e>bound+1e-9+1e-13).sum()))
 if tol==1e-5:
  for name,img in [('reference',ref),('bundle',out)]:Image.fromarray(np.uint8(np.clip(img,0,1)**.65*255+.5)).resize((384,384),Image.Resampling.NEAREST).save(ROOT/(name+'.png'))
# Independent positive control: parallel rays through one isotropic Gaussian, constant source.
# tau(x)=tau0 exp(-x²/2), I=1-exp(-tau); |I''|<=tau0+tau0² (global derivative bounds).
tau0=.7; H=tau0+tau0*tau0;xx0=np.linspace(-1,1,1025);exact=-np.expm1(-tau0*np.exp(-xx0**2/2));controls=[]
for stride in [32,16,8]:
 ix=np.arange(0,1025,stride);pred=np.interp(xx0,xx0[ix],exact[ix]);err=float(np.max(abs(pred-exact)));b=H*(2*stride/1024)**2/8;assert err<=b;controls.append(dict(samples=len(ix),error=err,bound=b))
r=dict(scene=results,reference_seconds=reference_time,positive_control=controls);(ROOT/'results.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
