from experiment import *
from PIL import ImageDraw
mp.mp.dps=100
r=json.loads((O/'results.json').read_text()); I=sp.I;eye=sp.eye(2);zero=sp.zeros(2);J=zero.row_join(eye).col_join(eye.row_join(zero)); K=sp.diag(1,0);N=zero.row_join(zero).col_join((I*K).row_join(zero));L=(I*sp.diag(1,2)).col_join(eye)
count=0;seen=set();cp=0
for t in [sp.Rational(k,8) for k in range(-16,25)]:
 M=sp.eye(4)+t*N; Lt=M*L
 assert M.conjugate().T*J*M==J and M.det()==1 and Lt.conjugate().T*J*Lt==zero and Lt.rank()==2 and (sp.eye(4)-t*N)*Lt==L
 valid=[p for p in PAIRS if Lt[list(p),:].det()!=0];seen.update(valid)
 for a in valid:
  A=Lt*Lt[list(a),:].inv()
  for b in valid:
   assert A*A[list(b),:].inv()==Lt*Lt[list(b),:].inv();count+=1
for X in [sp.Matrix([[2,1+I],[1-I,3]]),sp.Matrix([[1,2],[2,5]])]:
 Lt=(I*X).col_join(eye);assert Lt.conjugate().T*J*Lt==zero
 valid=[p for p in PAIRS if Lt[list(p),:].det()!=0];seen.update(valid)
 for a in valid:
  A=(Lt*Lt[list(a),:].inv()).applyfunc(sp.expand)
  for b in valid:
   assert (A*A[list(b),:].inv()-Lt*Lt[list(b),:].inv()).applyfunc(sp.expand_complex).applyfunc(sp.cancel)==sp.zeros(4,2);count+=1
rng=np.random.default_rng(16)
for z in [sp.Matrix([I,0,0,0])]+[sp.Matrix([int(a)+I*int(b) for a,b in rng.integers(-3,4,(4,2))]) for _ in range(20)]:
 for a in range(4):
  if z[a]==0:continue
  A=(z/z[a]).applyfunc(sp.expand_complex)
  for b in range(4):
   if z[b]==0:continue
   assert (A/A[b]-z/z[b]).applyfunc(sp.expand_complex).applyfunc(sp.cancel)==sp.zeros(4,1);cp+=1
r['exact']={'plane_transitions':count,'cp3_transitions':cp,'plane_charts_seen':sorted(seen),'conformal_path_points':41}
# Independent stable log cosh computation for net rapidity of two pure boosts.
def logcosh(x):return float(np.logaddexp(x,-x)-np.log(2.))
def net(a,b,theta):
 # use half-angle weights; never subtract nearly equal cosines
 w1=np.cos(theta/2)**2;w2=np.sin(theta/2)**2
 logc=float(np.logaddexp(np.log(w1)+logcosh(a+b) if w1 else -np.inf,np.log(w2)+logcosh(a-b) if w2 else -np.inf))
 logc=max(logc,0.)
 return logc+np.log1p(np.sqrt(-np.expm1(-2*logc)))
# angle defined as departure from alignment, with exact antiparallel handled separately
cases=[]
for a,b,th in [(20,20,0.),(100,100,1.2),(100,100,np.pi-1e-9),(100,99,.7),(100,100,2.5),(1,2,1.2)]:
 aa,bb,tt=map(mp.mpf,[a,b,th]);D=lambda x:mp.diag([mp.exp(x/2),mp.exp(-x/2)])
 rot=mp.matrix([[mp.cos(tt/2),-mp.sin(tt/2)],[mp.sin(tt/2),mp.cos(tt/2)]])
 A=rot*D(bb)*rot.T*D(aa); frob=sum(abs(A[i,j])**2 for i in range(2) for j in range(2))/2;ref=mp.acosh(frob);v=net(a,b,th)
 cases.append(dict(a=a,b=b,theta=th,net_eta=float(v),reference=float(ref),error=float(abs(mp.mpf(float(v))-ref))))
r['net_rapidity']=cases
# ensure animation's frame index is actually encoded; display labels disclose per-frame scene scaling
frames=[]
for i in range(48):
 e=18*i/47;s=10**(-e);d=grid(384,s);a=obs(d,s);b=obs(d,s,True);im=Image.new('RGB',(768,416));im.paste(Image.fromarray(np.concatenate([rgb(a),rgb(b)],axis=1)),(0,32));dr=ImageDraw.Draw(im);dr.text((8,4),f'Atlas | frame {i+1:02}/48 | scale 10^(-{e:.2f})',fill='white');dr.text((392,4),'Flattened global chart',fill='white');frames.append(im)
frames[0].save(O/'off_origin.gif',save_all=True,append_images=frames[1:],duration=100,loop=0,disposal=2);r['unlabelled_gif_frames']=r['animation_frames'];r['animation_frames']=Image.open(O/'off_origin.gif').n_frames;assert r['animation_frames']==48
(O/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(r['exact'],r['net_rapidity'],r['animation_frames'])
