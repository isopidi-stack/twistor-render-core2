"""Isolated PAOHA v0.11 exploratory experiments. Python standard library only."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import json, random, math
C=Counter()
def check(name, condition):
    assert condition, name
    C[name]+=1

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def tr(A): return list(zip(*A))
def mv(A,v): return [dot(r,v) for r in A]
def mm(A,B): return [[dot(r,c) for c in tr(B)] for r in A]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def refl(n): return [[F(i==j)-2*n[i]*n[j]/dot(n,n) for j in range(len(n))] for i in range(len(n))]
def sparse(A): return [(i,j,x) for i,r in enumerate(A) for j,x in enumerate(r) if x]
def apply(A,v,back=False):
    out=[F(0)]*len(v); work=0
    for i,j,x in sparse(A):
        if back:i,j=j,i
        if v[j]:out[i]+=x*v[j];work+=1
    return out,work

def profile(ops,f,g):
    fs=[f];fw=[0];gs=[g];bw=[0]
    for A in ops:
        v,w=apply(A,fs[-1]);fs.append(v);fw.append(fw[-1]+w)
    for A in reversed(ops):
        v,w=apply(A,gs[-1],True);gs.append(v);bw.append(bw[-1]+w)
    gs.reverse();bw.reverse(); out=[]
    expected=dot(g,fs[-1])
    for k,(a,b) in enumerate(zip(fs,gs)):
        check('meeting_pairing',dot(a,b)==expected)
        pair=sum(bool(x and y) for x,y in zip(a,b))
        out.append(dict(stage=k,forward_nonzero=sum(map(bool,a)),backward_nonzero=sum(map(bool,b)),forward_terms=fw[k],backward_terms=bw[k],pair_terms=pair,total_terms=fw[k]+bw[k]+pair))
    return out,expected,fs,gs

def finite():
    n=16; I=eye(n); rng=random.Random(1101)
    # Ideal passive mixing: each direction splits into itself and its partner with equal weights.
    def mix(bit):return [[F(1,2) if j in (i,i^bit) else F(0) for j in range(n)] for i in range(n)]
    def mirror(k):return [[F(i==(k-j)%n) for j in range(n)] for i in range(n)]
    def gate(ids):return [[F(i==j and i in ids) for j in range(n)] for i in range(n)]
    f=[F(i==0) for i in range(n)];g=[F(i==15) for i in range(n)]
    cases={'split_mix':[mix(b) for b in (1,2,4,8,1,2,4,8)],'mirror_gate':[mirror(0),mirror(3),gate(range(5)),mirror(0),mirror(3)],'dense':[mix(b) for b in (1,2,4,8)]*2}
    results={}
    for name,ops in cases.items():
        a,b=(f,g) if name!='dense' else ([F(1,n)]*n,[F(i+1,n) for i in range(n)])
        rows,val,fs,gs=profile(ops,a,b)
        results[name]={'profile':rows,'observation':str(val)}
        # Local invertible rational shears; not necessarily positivity-preserving coordinates.
        frames=[]; inv=[]
        for _ in fs:
            S=eye(n);Si=eye(n);i,j=rng.sample(range(n),2);q=F(rng.randint(1,7),3);S[i][j]=q;Si[i][j]=-q
            check('frame_inverse',mm(S,Si)==I);frames.append(S);inv.append(Si)
        for k,A in enumerate(ops):
            Ap=mm(mm(frames[k+1],A),inv[k]);fp=mv(frames[k],fs[k]);gp=mv(tr(inv[k]),gs[k]);gn=mv(tr(inv[k+1]),gs[k+1]);fn=mv(frames[k+1],fs[k+1])
            check('frame_forward',mv(Ap,fp)==fn);check('frame_backward',mv(tr(Ap),gn)==gp);check('frame_pairing',dot(gp,fp)==val)
    # Same current mass, different future gate output.
    p=f;q=[F(i==6) for i in range(n)];ones=[F(1)]*n;G=gate(range(5))
    check('hidden_now',dot(ones,p)==dot(ones,q));check('reactivated',dot(ones,mv(G,p))==1 and dot(ones,mv(G,q))==0)
    return results

def loop():
    x=[F(1),F(0),F(0)];y=[F(0),F(1),F(0)];z=[F(0),F(0),F(1)];I=eye(3)
    # Direction-space parallel transport along shortest great circle arcs of octant triangle.
    Rxy=[[0,-1,0],[1,0,0],[0,0,1]];Ryz=[[1,0,0],[0,0,-1],[0,1,0]];Rzx=[[0,0,1],[0,1,0],[-1,0,0]]
    R=mm(mm(Rzx,Ryz),Rxy)
    check('loop_direction',mv(R,x)==x);check('loop_transverse',mv(R,y)==z and mv(R,z)==[0,-1,0]);check('loop_orthogonal',mm(tr(R),R)==I)
    M=I
    for a,b in [(x,y),(y,z),(z,x)]:
        H=refl([u-v for u,v in zip(a,b)]);check('mirror_direction',mv(H,a)==b);M=mm(H,M)
    check('mirror_loop_direction',mv(M,x)==x);check('different_transport',M!=R)
    return {'geodesic_loop':R,'mirror_vector_map':M,'geodesic_screen_columns':[mv(R,y),mv(R,z)],'mirror_screen_columns':[mv(M,y),mv(M,z)]}

def grazing():
    # Physical unit sphere at origin, incoming +x from x=-2, downstream infinite plane x=3.
    # Reference suppresses sphere interaction on hit side (counterfactual, not actual miss).
    for k in range(1,129):
        p=F(k,2048);a=2*p/(1+p*p);y=(1-p*p)/(1+p*p);t=1-y;d=[1-2*a*a,2*a*y];hit=[-a,y]
        check('sphere_hit',dot(hit,hit)==1);check('reflection',mv(refl(hit),[F(1),F(0)])==d);check('unit_direction',dot(d,d)==1)
        check('grazing_identity',dot([d[0]-1,d[1]],[d[0]-1,d[1]])==4*a*a)
        check('plane_reachable',d[0]>0);Y=y+(3+a)*d[1]/d[0];check('downstream_gate',y<1<Y)
        check('plane_direction',mv(refl([F(1),F(0)]),d)==[-d[0],d[1]])
        check('quadratic_sensor_bound',2*a*a<=4*t);check('spot_bound_squared',(Y-y)**2<=F(32768,225)*t)
    # Midpoint quadrature in t, diagnostic only. Analytic bounds in specification.
    rows=[]
    for k in range(6,19,2):
        w=2.**(-k);n=8192;s=[0.,0.,0.,0.]
        for j in range(n):
            t=w*(j+.5)/n;a=math.sqrt(t*(2-t));y=1-t;dx=1-2*a*a;dy=2*a*y;Y=y+(3+a)*dy/dx
            for i,v in enumerate([dy,1-dx,Y-y,float(Y>1)-float(y>1)]):s[i]+=v*w/n
        bounds=[4*math.sqrt(2)/3*w**1.5,2*w*w,256*math.sqrt(2)/45*w**1.5,w]
        for v,b in zip(s,bounds):check('sampled_integral_within_bound',0<=v<=b*(1+1e-12))
        rows.append(dict(width=w,transverse=s[0],longitudinal=s[1],spot=s[2],gate=s[3],bounds=bounds))
    return rows

def main():
    results={'finite':finite(),'holonomy':loop(),'grazing':grazing()};results['checks']=dict(C);results['total']=sum(C.values())
    Path(__file__).with_name('results.json').write_text(json.dumps(results,indent=2,default=str)+'\n');print(json.dumps({'checks':dict(C),'total':sum(C.values()),'meeting':{k:[r['total_terms'] for r in v['profile']] for k,v in results['finite'].items()}},indent=2))
if __name__=='__main__':main()
