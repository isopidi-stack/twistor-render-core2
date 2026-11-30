/* Argon mathematical core: exact rational reference algebra. */
function createArgon(){
"use strict";
const fail=m=>{throw Error(m)},need=(b,m)=>{if(!b)fail(m)},abs=n=>n<0n?-n:n,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function Q(x,y=1n){need(typeof x==="bigint"&&typeof y==="bigint"&&y!==0n,"rational BigInt required");if(y<0n){x=-x;y=-y}let g=gcd(x,y);return [x/g,y/g]}
const q0=Q(0n),q1=Q(1n),q2=Q(2n);
function decimal(s){need(typeof s==="string","decimal text required");let m=/^([+-]?)(\d+)(?:\.(\d+))?(?:[eE]([+-]?\d+))?$/.exec(s);need(m&&s.length<=4096,"decimal syntax");let e=Number(m[4]||0)-(m[3]||"").length;need(Number.isSafeInteger(e)&&Math.abs(e)<=4096,"decimal exponent");let a=BigInt(m[2]+(m[3]||""))*(m[1]==="-"?-1n:1n);return e>=0?Q(a*10n**BigInt(e)):Q(a,10n**BigInt(-e))}
function binary64(x){need(typeof x==="number"&&Number.isFinite(x),"finite binary64");let v=new DataView(new ArrayBuffer(8));v.setFloat64(0,x);let b=v.getBigUint64(0),k=Number(b>>52n&2047n),n=(b&((1n<<52n)-1n))+(k?1n<<52n:0n),e=k?k-1075:-1074;if(b>>63n)n=-n;return e>=0?Q(n<<BigInt(e)):Q(n,1n<<BigInt(-e))}
const qa=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),qn=a=>[-a[0],a[1]],qs=(a,b)=>qa(a,qn(b)),qm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),qd=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),qe=(a,b)=>a[0]*b[1]===b[0]*a[1],qc=(a,b)=>{let n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0},qabs=a=>[abs(a[0]),a[1]],qsum=a=>a.reduce(qa,q0),qdot=(a,b)=>qsum(a.map((x,i)=>qm(x,b[i])));
function round(a){let [n,d]=a;let k=n/d,r=n%d;if(r<0n){k--;r+=d}return k+((2n*r>d||2n*r===d&&(k&1n)!==0n)?1n:0n)}
const C=(a=q0,b=q0)=>[a,b],ci=C(q0,q1),cz=C(),co=C(q1),ca=(a,b)=>C(qa(a[0],b[0]),qa(a[1],b[1])),cn=a=>a.map(qn),cs=(a,b)=>ca(a,cn(b)),cc=a=>C(a[0],qn(a[1])),cm=(a,b)=>C(qs(qm(a[0],b[0]),qm(a[1],b[1])),qa(qm(a[0],b[1]),qm(a[1],b[0]))),norm=a=>qa(qm(a[0],a[0]),qm(a[1],a[1])),cd=(a,b)=>cm(a,cc(b)).map(x=>qd(x,norm(b))),ce=(a,b)=>qe(a[0],b[0])&&qe(a[1],b[1]),c0=a=>ce(a,cz),scale=(a,q)=>a.map(x=>qm(x,q)),tr=a=>a[0].map((_,j)=>a.map(r=>r[j])),dag=a=>tr(a).map(r=>r.map(cc)),dot=(a,b)=>a.reduce((s,x,i)=>ca(s,cm(x,b[i])),cz),mv=(a,v)=>a.map(r=>dot(r,v)),mm=(a,b)=>a.map(r=>tr(b).map(v=>dot(r,v))),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?co:cz)),zero=(n,m)=>Array.from({length:n},()=>Array(m).fill(cz)),block=(a,b,c,d)=>a.map((r,i)=>r.concat(b[i])).concat(c.map((r,i)=>r.concat(d[i]))),ms=(a,q)=>a.map(r=>r.map(x=>scale(x,q))),mi=a=>a.map(r=>r.map(x=>cm(ci,x))),mn=a=>a.map(r=>r.map(cn)),me=(a,b)=>a.length===b.length&&a.every((r,i)=>r.length===b[i].length&&r.every((x,j)=>ce(x,b[i][j])));
function inv(a){let n=a.length;need(n>0&&a.every(r=>r.length===n),"square matrix");let m=a.map((r,i)=>r.concat(eye(n)[i]));for(let j=0;j<n;j++){let p=m.findIndex((r,k)=>k>=j&&!c0(r[j]));need(p>=0,"singular matrix");[m[j],m[p]]=[m[p],m[j]];let v=m[j][j];m[j]=m[j].map(x=>cd(x,v));for(let k=0;k<n;k++)if(k!==j){let t=m[k][j];m[k]=m[k].map((x,i)=>cs(x,cm(t,m[j][i])))}}return m.map(r=>r.slice(n))}
const J=block(zero(2,2),eye(2),eye(2),zero(2,2)),h=(a,b)=>dot(a.map(cc),mv(J,b)),same=(a,b)=>a.length===b.length&&a.some(x=>!c0(x))&&b.some(x=>!c0(x))&&a.every((x,i)=>a.every((y,j)=>ce(cm(x,b[j]),cm(y,b[i]))));
const H=([x,y,z])=>[[C(z),C(x,qn(y))],[C(x,y),C(qn(z))]];
function event(x,t=q0){need(x.length===3,"XYZ");let m=H(x);for(let i=0;i<2;i++)m[i][i]=cs(m[i][i],C(t));return m}
function plane(X){need(me(X,dag(X))&&X.length===2,"Hermitian event");return mi(X).concat(eye(2))}
function ray(X,p){need(p.length===2&&p.some(x=>!c0(x)),"nonzero spinor");return mv(plane(X),p)}
function nullRay(Z){return Z.length===4&&Z.some(x=>!c0(x))&&c0(h(Z,Z))}
function direction(p){let [a,b]=p,aa=norm(a),bb=norm(b),n=qa(aa,bb);need(n[0]>0n,"nonzero spinor");let v=cm(cc(a),b);return [qd(qm(q2,v[0]),n),qd(qm(q2,v[1]),n),qd(qs(aa,bb),n)]}
const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
function plucker(L){need(L.length===4&&L.every(r=>r.length===2),"plane shape");let p=pairs.map(([i,j])=>cs(cm(L[i][0],L[j][1]),cm(L[i][1],L[j][0])));need(p.some(x=>!c0(x)),"rank below two");return p}
function chart(L,pivot){let p=plucker(L);if(pivot===undefined)pivot=p.findIndex(x=>!c0(x));need(Number.isInteger(pivot)&&pivot>=0&&pivot<6&&!c0(p[pivot]),"singular chart");let rows=pairs[pivot];return {pivot,plane:mm(L,inv(rows.map(i=>L[i])))}}
const nullPlane=L=>{plucker(L);return me(mm(mm(dag(L),J),L),zero(2,2))};
function recoverEvent(L){need(nullPlane(L),"not null event plane");let a=chart(L,5).plane.slice(0,2).map(r=>r.map(x=>cm(cn(ci),x)));need(me(a,dag(a)),"not real event");return {xyz:[a[0][1][0],qn(a[0][1][1]),qd(qs(a[0][0][0],a[1][1][0]),q2)],t:qn(qd(qa(a[0][0][0],a[1][1][0]),q2)),X:a}}
function translation(dx,dt=q0){return block(eye(2),mi(event(dx,dt)),zero(2,2),eye(2))}
function shear(K,lower=false){need(me(K,dag(K)),"Hermitian shear");return lower?block(eye(2),zero(2,2),mi(K),eye(2)):block(eye(2),mi(K),zero(2,2),eye(2))}
function frame(S,Y){need(S.length===4&&S.every(s=>s.length===4),"reference shape");let a=S.map(s=>{let d=h(Y,s);need(!c0(d),"zero reference pairing");return mv(J,s).map(x=>cd(x,d))});return {C:a,B:inv(a)}}
const relation=(Z,f)=>mv(f.C,Z.map(cc)),unrelation=(r,f)=>mv(f.B,r).map(cc),metric=(Qm,f)=>mm(mm(dag(f.B),tr(Qm)),f.B);
function crossRatio(Z,Y,S,T){let a=qm(norm(h(Z,S)),norm(h(Y,T))),b=qm(norm(h(Z,T)),norm(h(Y,S)));need(qc(qa(a,b),q0)>0,"common zero");return qd(a,qa(a,b))}
function exponents(d){need(Number.isInteger(d)&&d>=1&&d<=10,"degree 1..10");let a=[];for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)for(let k=0;k<=d-i-j;k++)a.push([i,j,k,d-i-j-k]);return a}
function lift(r,d){need(r.length===4&&r.some(x=>!c0(x)),"nonzero CP3");return {degree:d,values:exponents(d).map(e=>e.reduce((v,n,i)=>{while(n--)v=cm(v,r[i]);return v},co))}}
function recoverLift(v){let ex=exponents(v.degree),values=v.values;need(values.length===ex.length,"lift shape");let get=e=>values[ex.findIndex(x=>x.every((n,i)=>n===e[i]))];let k=[0,1,2,3].find(i=>!c0(get([0,1,2,3].map(j=>j===i?v.degree:0))));need(k!==undefined,"no pure pivot");let r=[0,1,2,3].map(j=>{let e=[0,0,0,0];e[k]=v.degree-1;e[j]++;return get(e)});need(same(lift(r,v.degree).values,values),"not Veronese image");return r}
function quaternion(q){need(q.length===4,"quaternion xyzw");let [x,y,z,w]=q,n=qsum(q.map(a=>qm(a,a)));need(n[0]>0n,"zero quaternion");let A=[[C(w,qn(z)),C(qn(y),qn(x))],[C(y,qn(x)),C(w,z)]],R=tr([0,1,2].map(j=>{let p=[0,1,2].map(i=>i===j?q1:q0),X=ms(mm(mm(A,H(p)),dag(A)),qd(q1,n));return [X[0][1][0],qn(X[0][1][1]),X[0][0][0]]}));return {A,n,R}}
function pose(q,b){let {A,n,R}=quaternion(q),B=H(b),M=block(A,mi(mm(B,A)),zero(2,2),A),Ad=dag(A),N=block(Ad,mn(mi(mm(Ad,B))),zero(2,2),Ad);return {q,b,A,n,R,M,N}}
const matvec=(a,v)=>a.map(r=>qdot(r,v)),vadd=(a,b)=>a.map((x,i)=>qa(x,b[i])),vsub=(a,b)=>a.map((x,i)=>qs(x,b[i]));
function pixelRay(K,u,v){let [fx,fy,cx,cy]=K;need(fx[0]>0n&&fy[0]>0n,"positive focal lengths");return [qd(qs(Q(BigInt(u)),cx),fx),qn(qd(qs(Q(BigInt(v)),cy),fy)),qn(q1)]}
function predictDepth(k,u,v,camera,D){let d=matvec(camera.R,pixelRay(camera.K,u,v));return d.map((x,i)=>round(qa(qm(Q(D),camera.b[i]),qm(Q(k),x))))}
function encodeDepth(P,u,v,camera,D){need(D>0n,"positive lattice scale");let local=matvec(tr(camera.R),vsub(P.map(x=>Q(x,D)),camera.b)),k=round(qm(Q(-D),local[2]));let pred=predictDepth(k,u,v,camera,D);return {k,rho:P.map((x,i)=>x-pred[i])}}
const decodeDepth=(e,u,v,camera,D)=>predictDepth(e.k,u,v,camera,D).map((x,i)=>x+e.rho[i]);
function encodeLocal(P,a,q){let {R}=quaternion(q.map(x=>Q(x))),p=P.map((x,i)=>Q(x-a[i])),local=matvec(tr(R),p).map(round),hat=matvec(R,local.map(x=>Q(x))).map(round),rho=P.map((x,i)=>x-a[i]-hat[i]);need(rho.every(x=>abs(x)<=1n),"ternary theorem violated");return {local,rho}}
function decodeLocal(e,a,q){let {R}=quaternion(q.map(x=>Q(x)));return matvec(R,e.local.map(x=>Q(x))).map((x,i)=>round(x)+a[i]+e.rho[i])}
function differences(a,shape,axes,inverse=false){need(shape.every(n=>Number.isSafeInteger(n)&&n>0)&&shape.reduce((x,y)=>x*y,1)===a.length&&a.every(x=>typeof x==="bigint"),"array shape");need(new Set(axes).size===axes.length&&axes.every(i=>Number.isInteger(i)&&i>=0&&i<shape.length),"axes");let b=a.slice();for(let ax of inverse?axes.slice().reverse():axes){let s=shape.slice(ax+1).reduce((x,y)=>x*y,1),old=b.slice();for(let i=0;i<b.length;i++)if(Math.floor(i/s)%shape[ax]>0)b[i]=inverse?b[i]+b[i-s]:old[i]-old[i-s]}return b}
function packResidual(a){let bytes=new Uint8Array(Math.ceil(a.length/4)),escape=[];a.forEach((x,i)=>{need(typeof x==="bigint","integer residual");let c=x>=-1n&&x<=1n?Number(x+1n):3;if(c===3)escape.push(x.toString());bytes[i>>2]|=c<<((i%4)*2)});return {count:a.length,bytes:Array.from(bytes),escape}}
function unpackResidual(p){need(Number.isSafeInteger(p.count)&&p.count>=0&&p.bytes.length===Math.ceil(p.count/4)&&p.bytes.every(x=>Number.isInteger(x)&&x>=0&&x<=255),"packed residual shape");if(p.count%4)need(p.bytes.at(-1)>>(2*(p.count%4))===0,"padding");let j=0,a=Array.from({length:p.count},(_,i)=>{let c=p.bytes[i>>2]>>((i%4)*2)&3;if(c!==3)return BigInt(c-1);need(j<p.escape.length&&/^-?(0|[1-9]\d*)$/.test(p.escape[j]),"escape");let x=BigInt(p.escape[j++]);need(abs(x)>1n,"noncanonical escape");return x});need(j===p.escape.length,"escape tail");return a}
function cliqueGroups(points,views,edges,limit){need(points.length===views.length&&limit>=0n,"group shape");let adj=points.map(()=>new Set());for(let [a,b] of edges){need(a>=0&&a<points.length&&b>=0&&b<points.length&&a!==b,"edge");if(views[a]===views[b])continue;let d=points[a].reduce((s,x,j)=>s+(x-points[b][j])**2n,0n);if(d<=limit*limit){adj[a].add(b);adj[b].add(a)}}let group=new Array(points.length).fill(-1),anchors=[],members=[];for(let a=0;a<points.length;a++){if(group[a]>=0)continue;let g=[a];for(let b of [...adj[a]].sort((x,y)=>x-y))if(group[b]<0&&g.every(i=>views[i]!==views[b]&&adj[i].has(b)))g.push(b);for(let b of g)group[b]=anchors.length;anchors.push(points[a].slice());members.push(g)}return {group,anchors,members,residual:points.map((p,i)=>p.map((x,j)=>x-anchors[group[i]][j]))}}
const decodeGroups=g=>g.group.map((id,i)=>g.anchors[id].map((x,j)=>x+g.residual[i][j]));
function project(P,camera){let p=matvec(tr(camera.R),vsub(P,camera.b)),s=qn(p[2]);if(s[0]<=0n)return {status:"behind"};let [fx,fy,cx,cy]=camera.K;return {status:"front",depth:s,u:qa(qm(fx,qd(p[0],s)),cx),v:qs(cy,qm(fy,qd(p[1],s)))}}
function visibility(pred,observed,tol){need(qc(tol,q0)>=0,"negative tolerance");if(pred.status!=="front")return pred.status;if(!observed||qc(observed[0],q0)<=0||qc(observed[0],observed[1])>0)return "unresolved";if(qc(pred.depth,qa(observed[1],tol))>0)return "occlusion_candidate";if(qc(pred.depth,qs(observed[0],tol))<0)return "foreground_conflict";return "depth_compatible_candidate"}
function exactAdmission(x,target,eps){need(qc(eps,q0)>=0,"negative tolerance");return qc(qabs(qs(x,target)),eps)<=0}
const stringify=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v);
return {Q,decimal,binary64,qa,qs,qm,qd,qe,qc,qabs,round,C,ci,co,cz,ca,cm,cc,cd,ce,norm,mm,mv,dag,tr,inv,eye,ms,me,J,h,same,H,event,plane,ray,nullRay,direction,plucker,chart,nullPlane,recoverEvent,translation,shear,frame,relation,unrelation,metric,crossRatio,lift,recoverLift,quaternion,pose,pixelRay,predictDepth,encodeDepth,decodeDepth,encodeLocal,decodeLocal,differences,packResidual,unpackResidual,cliqueGroups,decodeGroups,project,visibility,exactAdmission,stringify};
}
function createOptics(){
const P=192n,F=1n<<P,Z=[0n,0n],O=[F,F],TWO=[2n*F,2n*F];
const fl=(a,b)=>{if(b<=0n)throw Error("den");let q=a/b;return a<0n&&a%b!==0n?q-1n:q},ce=(a,b)=>-fl(-a,b),lo=(...a)=>a.reduce((x,y)=>x<y?x:y),hi=(...a)=>a.reduce((x,y)=>x>y?x:y),abs=x=>x<0n?-x:x;
const I=(n,d=1n)=>[fl(BigInt(n)*F,BigInt(d)),ce(BigInt(n)*F,BigInt(d))],pt=x=>[x,x],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){let p=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return [fl(lo(...p),F),ce(hi(...p),F)]}
function div(a,b){if(b[0]<=0n)throw Error("nonpositive divisor");let l=[],h=[];for(let x of a)for(let y of b){l.push(fl(x*F,y));h.push(ce(x*F,y))}return [lo(...l),hi(...h)]}
const sq=a=>[a[0]<=0n&&a[1]>=0n?0n:fl(lo(a[0]*a[0],a[1]*a[1]),F),ce(hi(a[0]*a[0],a[1]*a[1]),F)];
const pos=a=>[hi(0n,a[0]),hi(0n,a[1])],clip01=a=>[hi(0n,a[0]),lo(F,a[1])],sum=a=>a.reduce(add,Z),intersect=(a,b)=>{let q=[hi(a[0],b[0]),lo(a[1],b[1])];if(q[0]>q[1])throw Error("disjoint enclosures");return q};
const dv=new DataView(new ArrayBuffer(8));function from(x){if(!Number.isFinite(x))throw Error("nonfinite");dv.setFloat64(0,x);let b=dv.getBigUint64(0),sg=b>>63n?-1n:1n,k=Number((b>>52n)&2047n),m=b&((1n<<52n)-1n);let n=sg*(k?m+(1n<<52n):m),e=BigInt(k?k-1075:-1074)+P;return e>=0n?pt(n<<e):[fl(n,1n<<(-e)),ce(n,1n<<(-e))]}
const num=x=>Number(x)/2**Number(P),show=a=>[num(a[0]),num(a[1])],width=a=>num(a[1]-a[0]),raw=a=>a.map(String);
function isqrt(n){if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function sqrt(a){if(a[0]<0n)throw Error("sqrt interval");let l=isqrt(a[0]*F),u=isqrt(a[1]*F);return [l,u*u===a[1]*F?u:u+1n]}
function atanInv(q){let s=Z,term=I(1,q);for(let n=0;n<180;n++){let v=div(term,I(2*n+1));s=n%2?sub(s,v):add(s,v);term=div(term,I(q*q));let next=div(term,I(2*n+3));if(next[1]<=1n||n===179){return n%2?add(s,[0n,next[1]]):add(s,[-next[1],0n])}}throw Error("atan")}
const PI=sub(mul(I(16),atanInv(5)),mul(I(4),atanInv(239))),SQPI=sqrt(PI);
let stats={expPointCalls:0,erfSeriesCalls:0,erfcAsymptoticCalls:0,farTailCalls:0,ampBoundCells:0};
function expPoint(x){stats.expPointCalls++;if(x<0n)throw Error("exp sign");if(x===0n)return O;if(x>=P*F)return [0n,1n];let a=pt(x),k=0;while(a[1]>F/2n){a=[fl(a[0],2n),ce(a[1],2n)];k++}
let t=O,s=O;for(let n=1;n<=60;n++){t=div(mul(t,a),I(n));s=n%2?sub(s,t):add(s,t)}
let next=div(mul(t,a),I(61));s=clip01(add(s,[-next[1],0n]));for(let j=0;j<k;j++)s=sq(s);return clip01(s)}
function expNeg(a){if(a[0]<0n)throw Error("exp interval sign");let l=expPoint(a[1]),h=a[0]===a[1]?l:expPoint(a[0]);return [l[0],h[1]]}
function erfPointPos(x){if(x===0n)return Z;if(x<0n)throw Error("erf positive");let a=pt(x),x2=sq(a);if(x>=6n*F){stats.erfcAsymptoticCalls++;if(x2[0]>=P*F){stats.farTailCalls++;return [F-1n,F]}
 // erfc(x) = exp(-x²)/(sqrt(pi)*x) times alternating asymptotic series; remainder has next sign and at most next term.
 let t=O,s=O;for(let n=1;n<=24;n++){t=div(mul(t,I(2*n-1)),mul(TWO,x2));s=n%2?sub(s,t):add(s,t)}
 let next=div(mul(t,I(49)),mul(TWO,x2));s=pos(add(s,[-next[1],0n]));let tail=mul(div(expNeg(x2),mul(SQPI,a)),s);return clip01(sub(O,tail))}
 stats.erfSeriesCalls++;let term=a,s=a;
 // alternating integral Taylor series; from n>=36 onwards terms decrease for x<6.
 for(let n=1;n<=180;n++){term=div(mul(mul(term,x2),I(2*n-1)),I(n*(2*n+1)));s=n%2?sub(s,term):add(s,term);if(n>=36&&term[1]<=F/(1n<<140n)||n===180){let next=div(mul(mul(term,x2),I(2*n+1)),I((n+1)*(2*n+3)));s=add(s,n%2?[0n,next[1]]:[-next[1],0n]);return clip01(mul(div(TWO,SQPI),s))}}
 throw Error("erf")}
function erfPoint(x){return x<0n?neg(erfPointPos(-x)):erfPointPos(x)}
function erf(a){let b=erfPoint(a[0]);return [b[0],lo(F,b[1]+2n*(a[1]-a[0]))]} // monotone, derivative <=2
const erfc=a=>sub(O,erf(a));
function dot(a,b){return sum(a.map((x,i)=>mul(x,b[i])))}
const vm=(a,b)=>a.map((x,i)=>sub(x,b[i])),vs=(a,s)=>a.map(x=>mul(x,s));

function rational(q){if(!Array.isArray(q)||q.length!==2||typeof q[0]!=="bigint"||typeof q[1]!=="bigint"||q[1]<=0n)throw Error("exact rational required");return I(q[0],q[1])}
function exactVec(v){if(v.length!==3)throw Error("3-vector required");return v.map(rational)}
function coeff(H,s){
 let d=exactVec(H.direction),v=vm(exactVec(H.origin),exactVec(s.center)),axis=exactVec(s.axis),w=rational(s.weight),width=rational(s.width),length=rational(s.length);
 if(w[0]<0n||width[0]<=0n||length[0]<=0n)throw Error("positive metric widths and nonnegative weight required");
 let iv=div(O,sq(width)),lv=div(O,sq(length)),dvM=sub(lv,iv),axis2=sum(axis.map(sq));
 // Q=iv I+(lv-iv) aa^T. A conservative lower eigenvalue bound works for either sign.
 let pd=add(iv,mul([lo(0n,dvM[0]),lo(0n,dvM[1])],axis2));if(pd[0]<=0n)throw Error("metric positivity unresolved");
 function metric(a,b){return add(mul(iv,dot(a,b)),mul(dvM,mul(dot(a,axis),dot(b,axis))))}
 let A=metric(d,d),B=metric(d,v);if(A[0]<=0n)throw Error("ray metric unresolved");
 let peak=neg(div(B,A)),perp=vm(v,vs(d,div(B,A))),C=pos(metric(perp,perp)),amp=mul(w,expNeg(div(C,TWO)));
 return {A,peak,C,amp,root:sqrt(div(A,TWO)),factor:mul(amp,sqrt(div(PI,mul(TWO,A))))}
}
function at(q,t){return erf(mul(q.root,sub(t,q.peak)))}
function depth(q,a,b,fa,fb){let cap=mul(q.amp,sub(b,a));if(q.amp[1]<F/(1n<<60n))return [0n,cap[1]];return intersect(pos(mul(q.factor,sub(fb,fa))),[0n,cap[1]])}
const oneMinusExp=t=>clip01(sub(O,expNeg(t)));
const compose=(a,b)=>[mul(a[0],b[0]),...a.slice(1).map((x,j)=>add(x,mul(a[0],b[j+1])))];
function evaluate(H,sources,N=64,end=[10n,1n]){
 if(!Number.isInteger(N)||N<1||N>4096||!sources.length||sources.length>1024||end[0]<=0n)throw Error("optical input scope");
 // Exact rational direction must be unit; optical coordinate is physical spatial length.
 let len=H.direction.reduce((s,x)=>[s[0]*x[1]*x[1]+x[0]*x[0]*s[1],s[1]*x[1]*x[1]],[0n,1n]);if(len[0]!==len[1])throw Error("unit direction required");
 let colors=[],groups=[],groupKeys=[];
 for(let s of sources){let color=exactVec(s.color);if(color.some(x=>x[0]<0n))throw Error("nonnegative source colors required");let key=s.color.map(q=>q.map(String).join("/")).join(",");let g=groupKeys.indexOf(key);if(g<0){g=groups.length;groups.push([]);groupKeys.push(key);colors.push(color)}groups[g].push(colors.length&&groups.reduce((a,b)=>a+b.length,0))}
 let qs=sources.map(s=>coeff(H,s)),edges=Array.from({length:N+1},(_,i)=>I(BigInt(i)*end[0],BigInt(N)*end[1])),all=qs.map(q=>q.amp[1]<F/(1n<<60n)?null:edges.map(t=>at(q,t)));
 let state=[O,Z,Z,Z],cells=[],total=Z;
 for(let k=0;k<N;k++){
  let t=qs.map((q,i)=>depth(q,edges[k],edges[k+1],all[i]?.[k],all[i]?.[k+1])),tau=sum(t),T=expNeg(tau),mass=oneMinusExp(tau),gd=groups.map(g=>sum(g.map(i=>t[i]))),gc=gd.map((a,i)=>{let u=oneMinusExp(a),b=sum(gd.filter((_,j)=>j!==i)),l=mul(expNeg(b),u);return [l[0],u[1]]});
  // All group contributions are nonnegative. Center at the last group to retain cancellation.
  let base=colors.at(-1),E=base.map((s,j)=>{
   let v=add(mul(s,mass),sum(colors.slice(0,-1).map((c,i)=>mul(sub(c[j],s),gc[i]))));
   let independent=sum(colors.map((c,i)=>mul(c[j],gc[i])));
   let range=mul([lo(...colors.map(c=>c[j][0])),hi(...colors.map(c=>c[j][1]))],mass);
   return intersect(intersect(v,independent),range)
  });
  let op=[T,...E];state=compose(state,op);total=add(total,tau);cells.push({depths:t.map(raw),operator:op.map(raw)})
 }
 state[0]=intersect(state[0],expNeg(total));
 return {gridBits:Number(P),intervals:state.map(raw),approximateEndpoints:state.map(show),widths:state.map(width),cells,coefficients:qs.map(q=>Object.fromEntries(Object.entries(q).map(([k,v])=>[k,raw(v)]))),domain:end.map(String),qualification:"Exact represented rational unit ray; finite static Gaussian absorption/emission, no scattering or motion during flight. Raw integer interval endpoints authoritative."}
}
function admission(interval,x,eps){let a=interval.map(BigInt),p=rational(x),e=rational(eps);if(e[0]<0n||a[0]>a[1])throw Error("admission input");return hi(abs(p[0]-a[1]),abs(p[1]-a[0]))<=e[0]}
return {evaluate,admission,expNeg,erf,rational,gridBits:Number(P),compose,pi:raw(PI)};

}

function engine(){
 const a=createArgon(),o=createOptics();
 const freeze=x=>{if(x&&typeof x==='object'&&!Object.isFrozen(x)){Object.values(x).forEach(freeze);Object.freeze(x)}return x};
 function observe(X,pi,sources,options={}){
  const Z=a.ray(X,pi),origin=a.recoverEvent(a.plane(X)).xyz,direction=a.direction(pi);
  if(!a.nullRay(Z))throw Error("null incidence");
  const history=o.evaluate({origin,direction},sources,options.intervals??64,options.end??a.Q(10n));
  return freeze({Z,event:X.map(r=>r.map(c=>c.map(q=>q.slice()))),pi:pi.map(c=>c.map(q=>q.slice())),origin,direction,sources:sources.map(s=>({center:s.center.map(q=>q.slice()),axis:s.axis.map(q=>q.slice()),width:s.width.slice(),length:s.length.slice(),weight:s.weight.slice(),color:s.color.map(q=>q.slice())})),history});
 }
 function observeFrame(X,spinors,sources,options={}){
  // A detector is an observation label, not scene geometry. Retain each raw history.
  return spinors.map(pi=>observe(X,pi,sources,options));
 }
 
 function transportChain(Z,matrices){let state=Z;for(let M of matrices)state=a.mv(M,state);return state}
 function reverseChain(Z,matrices){return transportChain(Z,matrices.slice().reverse().map(a.inv))}
 function lorentz(A,pi){let det=a.ca(a.cm(A[0][0],A[1][1]),a.cm(a.C(a.Q(-1n)),a.cm(A[0][1],A[1][0])));if(!a.ce(det,a.co))throw Error("SL(2,C) required");let B=a.inv(a.dag(A)),p=a.mv(B,pi),n=v=>v.map(a.norm).reduce(a.qa,a.Q(0n));return {pi:p,doppler:a.qd(n(p),n(pi)),event:X=>a.mm(a.mm(A,X),a.dag(A))}}
 function dualPair(f,g){return f.map((x,i)=>a.cm(a.cc(g[i]),x)).reduce(a.ca,a.cz)}
 function dualHistory(f,g,matrices){let forward=[f],backward=new Array(matrices.length+1);for(let M of matrices)forward.push(a.mv(M,forward.at(-1)));backward[matrices.length]=g;for(let i=matrices.length-1;i>=0;i--)backward[i]=a.mv(a.dag(matrices[i]),backward[i+1]);return {forward,backward,pairings:forward.map((x,i)=>dualPair(x,backward[i]))}}
 function intersectHistories(x,y){if(x.gridBits!==y.gridBits||x.intervals.length!==y.intervals.length)throw Error("incompatible grids");return x.intervals.map((v,i)=>{let [l,h]=v.map(BigInt),[a0,b0]=y.intervals[i].map(BigInt);l=l>a0?l:a0;h=h<b0?h:b0;if(l>h)throw Error("disjoint histories");return [String(l),String(h)]})}
 // Only intersect observations from identical source expression and domain.
 function refineObservation(old,sources,options){if(a.stringify(old.sources)!==a.stringify(sources.map(s=>({center:s.center,axis:s.axis,width:s.width,length:s.length,weight:s.weight,color:s.color})))||a.stringify(old.history.domain)!==a.stringify((options.end??a.Q(10n)).map(String)))throw Error("different optical expression");let fresh=observe(old.event,old.pi,sources,options);return {previous:old,current:fresh,intersection:intersectHistories(old.history,fresh.history)}}
 function encodeState(x){return JSON.stringify(x,(_,v)=>typeof v==="bigint"?{$argonInteger:v.toString()}:v)}
 function decodeState(s){return JSON.parse(s,(_,v)=>{if(v&&typeof v==="object"&&Object.hasOwn(v,"$argonInteger")){if(Object.keys(v).length!==1||typeof v.$argonInteger!=="string"||! /^(0|-?[1-9][0-9]*)$/.test(v.$argonInteger))throw Error("integer tag");return BigInt(v.$argonInteger)}return v})}
 function renderFrame(X,spinors,sources,width,height,options={}){
 if(!Number.isSafeInteger(width)||!Number.isSafeInteger(height)||width<=0||height<=0||width*height!==spinors.length)throw Error("detector shape");
 const observations=observeFrame(X,spinors,sources,options),F=1n<<BigInt(o.gridBits);
 function display(n){n=BigInt(n);n=n<0n?0n:n>F?F:n;return Number(a.round(a.Q(255n*n,F)))}
 const pixels=observations.map(obs=>{let rgb=obs.history.intervals.slice(1).map(v=>v.map(display));return rgb.every(v=>v[0]===v[1])?rgb.map(v=>v[0]):null});
 return freeze({width,height,pixels,observations,unresolved:pixels.filter(p=>p===null).length,displayRule:"linear clamp [0,1], nearest-even 8-bit; admit only identical endpoint codes"});
 }
 function observerClosure(observers,transports){
 if(!observers.length||!observers[0].length)throw Error("observer dimensions");
 const n=observers[0].length;if(n>64||observers.some(v=>v.length!==n)||transports.some(M=>M.length!==n||M.some(r=>r.length!==n)))throw Error("observer dimensions");
 const basis=[],pivots=[];
 const neg=x=>a.cm(a.C(a.Q(-1n)),x);
 function add(v){v=v.slice();for(let i=0;i<basis.length;i++){let c=v[pivots[i]];v=v.map((x,j)=>a.ca(x,neg(a.cm(c,basis[i][j]))))}
 let p=v.findIndex(x=>!a.ce(x,a.cz));if(p<0)return false;
 let c=v[p];v=v.map(x=>a.cd(x,c));basis.push(v);pivots.push(p);return true}
 observers.forEach(add);for(let i=0;i<basis.length;i++)for(let M of transports)add(a.mv(a.dag(M),basis[i]));
 return {dimension:basis.length,basis,annihilates:v=>basis.every(g=>a.ce(dualPair(v,g),a.cz))}
 }
 function hierarchyAddress(P,origin,scales=[3200n,800n,200n]){if(P.length!==3||origin.length!==3||!scales.length||scales.some((x,i)=>typeof x!=="bigint"||x<=0n||(i>0&&scales[i-1]%x!==0n)))throw Error("nested scales");return scales.map(s=>P.map((x,i)=>{let v=x-origin[i],q=v/s;return v<0n&&v%s?q-1n:q}))}
 // Reference capture codec: measured attributes, acquisition identity and exact coordinate residuals.
// Deliberately no claim that an arbitrary RGB image determines geometry.
 function encodeCapture({width,height,frames,denominator,convention="H_MINUS_CT_I",geometryAxes=[2,1],rgbAxes=[1]}){
 if(convention!=="H_MINUS_CT_I"||typeof denominator!=="bigint"||denominator<=0n||!Number.isSafeInteger(width)||!Number.isSafeInteger(height)||width<=0||height<=0||!frames.length)throw Error("capture contract");
 let n=width*height,models=[],k=[],rho=[],rgb=[];
 for(let f of frames){
 if(f.xyz.length!==n||f.rgb.length!==n||f.xyz.some(p=>p.length!==3||p.some(x=>typeof x!=="bigint"))||f.rgb.some(p=>p.length!==3||p.some(x=>typeof x!=="bigint")))throw Error("capture record shape");
 let model={id:f.id,timestamp:f.timestamp,q:f.camera.q,b:f.camera.b,K:f.camera.K},cam={...a.pose(model.q,model.b),K:model.K};
 models.push(model);
 for(let i=0;i<n;i++){let e=a.encodeDepth(f.xyz[i],i%width,Math.floor(i/width),cam,denominator);k.push(e.k);rho.push(...e.rho);rgb.push(...f.rgb[i])}
 }
 return {schema:"ARGON_CAPTURE_REFERENCE_V1",convention,width,height,denominator,models,geometryAxes,rgbAxes,depth:a.differences(k,[frames.length,height,width,1],geometryAxes),residual:a.packResidual(rho),rgb:a.differences(rgb,[frames.length,height,width,3],rgbAxes)};
 }
 function decodeCapture(p){
 if(p.schema!=="ARGON_CAPTURE_REFERENCE_V1"||p.convention!=="H_MINUS_CT_I"||typeof p.denominator!=="bigint"||p.denominator<=0n)throw Error("capture schema");
 let n=p.width*p.height,T=p.models.length,k=a.differences(p.depth,[T,p.height,p.width,1],p.geometryAxes,true),rho=a.unpackResidual(p.residual),rgb=a.differences(p.rgb,[T,p.height,p.width,3],p.rgbAxes,true);
 if(rho.length!==3*T*n)throw Error("residual length");
 return {width:p.width,height:p.height,denominator:p.denominator,convention:p.convention,frames:p.models.map((m,t)=>{let camera={...a.pose(m.q,m.b),K:m.K},xyz=[],colors=[];for(let i=0;i<n;i++){let j=t*n+i;xyz.push(a.decodeDepth({k:k[j],rho:rho.slice(3*j,3*j+3)},i%p.width,Math.floor(i/p.width),camera,p.denominator));colors.push(rgb.slice(3*j,3*j+3))}return {id:m.id,timestamp:m.timestamp,camera,xyz,rgb:colors}})};
 }
 function encodeAtlas(points,patches,assignment,groups=null){
 if(points.length!==assignment.length||!patches.length)throw Error("atlas shape");
 let local=[],rho=[];
 for(let i=0;i<points.length;i++){let p=patches[assignment[i]];if(!p)throw Error("atlas patch");let e=a.encodeLocal(points[i],p.anchor,p.quaternion);local.push(e.local);rho.push(...e.rho)}
 // Optional observation groups must reference precisely the input anchors.
 if(groups&&(groups.anchors.length!==points.length||a.stringify(groups.anchors)!==a.stringify(points)))throw Error("atlas group anchors");
 return {schema:"ARGON_ATLAS_REFERENCE_V1",patches,assignment,local,residual:a.packResidual(rho),observations:groups?{group:groups.group,residual:groups.residual}:null};
 }
 function decodeAtlas(p){
 if(p.schema!=="ARGON_ATLAS_REFERENCE_V1"||p.assignment.length!==p.local.length)throw Error("atlas schema");
 let rho=a.unpackResidual(p.residual);if(rho.length!==p.local.length*3)throw Error("atlas residual length");
 let anchors=p.local.map((q,i)=>{let patch=p.patches[p.assignment[i]];return a.decodeLocal({local:q,rho:rho.slice(3*i,3*i+3)},patch.anchor,patch.quaternion)});
 return {anchors,observations:p.observations?a.decodeGroups({...p.observations,anchors}):null};
 }
 return {...a,optics:o,observe,observeFrame,renderFrame,transportChain,reverseChain,lorentz,dualHistory,observerClosure,hierarchyAddress,refineObservation,encodeState,decodeState,encodeCapture,decodeCapture,encodeAtlas,decodeAtlas};
}
if(typeof module!=="undefined")module.exports={engine};
