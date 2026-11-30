/* M21 bounded optical laboratory. node experiment.js */
function m21(data,prior){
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
const iv=div(O,sq(from(data.geometry.width))),lv=div(O,sq(from(data.geometry.length))),dvM=sub(lv,iv),sources=data.geometry.scene.map((s,k)=>({center:s.o.map(from),axis:s.a.map(from),color:prior.model.sourceFunctions[k].map(from)}));
function coeff(H,s){let d=H.direction.map(from),v=vm(H.origin.map(from),s.center);let pd=sub(iv,mul(neg(dvM),dot(s.axis,s.axis)));if(pd[0]<=0n)throw Error("metric PSD not established");function metric(a,b){return add(mul(iv,dot(a,b)),mul(dvM,mul(dot(a,s.axis),dot(b,s.axis))))}
let A=metric(d,d),B=metric(d,v);if(A[0]<=0n)throw Error("ray quadratic");let peak=neg(div(B,A)),perp=vm(v,vs(d,div(B,A))),C=pos(metric(perp,perp)),amp=mul(I(3),expNeg(div(C,TWO)));return {A,peak,C,amp,root:sqrt(div(A,TWO)),factor:mul(amp,sqrt(div(PI,mul(TWO,A))))}}
function at(q,t){return erf(mul(q.root,sub(t,q.peak)))}
function depth(q,a,b,fa,fb){let cap=mul(q.amp,sub(b,a));if(q.amp[1]<F/(1n<<60n)){stats.ampBoundCells++;return [0n,cap[1]]}return intersect(pos(mul(q.factor,sub(fb,fa))),[0n,cap[1]])}
const oneMinusExp=t=>clip01(sub(O,expNeg(t)));
function gPoint(t){if(t===0n)return O;if(t<=F/(1n<<60n))return [F-ce(t,2n),F];return div(oneMinusExp(pt(t)),pt(t))}
function g(t){return [gPoint(t[1])[0],gPoint(t[0])[1]]}
const compose=(a,b)=>[mul(a[0],b[0]),...a.slice(1).map((x,j)=>add(x,mul(a[0],b[j+1])))];
function cell(t){let A=sum(t.filter((_,i)=>i%2===0)),B=sum(t.filter((_,i)=>i%2===1)),tau=add(A,B),T=expNeg(tau),total=clip01(sub(O,T)),u=oneMinusExp(A),l=mul(expNeg(B),u),EC=[l[0],u[1]],S=sources[0].color,R=sources[1].color;
 // actual emission from group C and A. Both colors nonnegative; enforce total source envelope.
 const exact=S.map((s,j)=>{let e=add(mul(R[j],total),mul(sub(s,R[j]),EC));let range=mul([lo(s[0],R[j][0]),hi(s[1],R[j][1])],total);return intersect(e,range)});
 const approx=S.map((s,j)=>mul(g(tau),add(mul(s,A),mul(R[j],B))));
 return {physical:[T,...exact],mixture:[T,...approx],tau}}
function encloses(a,x){let b=from(x);return a[0]<=b[0]&&a[1]>=b[1]}
function evaluate(H,N){let qs=sources.map(s=>coeff(H,s)),edges=Array.from({length:N+1},(_,i)=>I(i*10,N)),all=qs.map(q=>q.amp[1]<F/(1n<<60n)?null:edges.map(t=>at(q,t)));
let state=[O,Z,Z,Z],mixture=[O,Z,Z,Z],cells=[],total=Z;
for(let k=0;k<N;k++){let t=qs.map((q,i)=>depth(q,edges[k],edges[k+1],all[i]?.[k],all[i]?.[k+1])),c=cell(t);state=compose(state,c.physical);mixture=compose(mixture,c.mixture);total=add(total,c.tau);cells.push({depths:t.map(raw),physical:c.physical.map(raw),mixture:c.mixture.map(raw)})}
let globalT=expNeg(total);state[0]=intersect(state[0],globalT);mixture[0]=intersect(mixture[0],globalT);
let p=prior.evidence.find(x=>x.camera===H.camera).odeReference;let report={camera:H.camera,pixel:H.pixel,N,physical:state.map(show),physicalWidths:state.map(width),mixture:mixture.map(show),mixtureWidths:mixture.map(width),rk4Reference:p,rk4InsidePhysical:state.map((v,i)=>encloses(v,p[i])),rawPhysical:state.map(raw),rawMixture:mixture.map(raw),roundedPhysicalMidpoint:state.map(v=>num((v[0]+v[1])/2n)),admission:[]};
for(let eps of [1e-2,1e-3,1e-4,1e-5,1e-6,1e-10,1e-15,1e-17]){let e=from(eps);report.admission.push({epsilon:eps,components:state.map((v,i)=>{let mid=from(report.roundedPhysicalMidpoint[i]);return hi(abs(mid[1]-v[0]),abs(v[1]-mid[0]))<=e[0]})})}
return {report,evidence:{camera:H.camera,N,coefficients:qs.map(q=>Object.fromEntries(Object.entries(q).map(([k,v])=>[k,raw(v)]))),cells,physical:state.map(raw),mixture:mixture.map(raw)}}
}
// Function test vectors; independent overlap verification is in verify.js.
let funcs=[];for(let x of [0,.125,1,2,5,6,8,12,20,100,200]){let a=from(x),e=expNeg(a),f=erf(a),c=erfc(a);funcs.push({x,exp:show(e),expWidth:width(e),erf:show(f),erfWidth:width(f),erfc:show(c),erfcWidth:width(c),raw:{exp:raw(e),erf:raw(f),erfc:raw(c)}})}
let reports=[],evidence=[];for(let H of data.histories){for(let N of [64,256,1024]){let r=evaluate(H,N);reports.push(r.report);if(N===256)evidence.push(r.evidence)}}
return {gridBits:Number(P),pi:raw(PI),functions:funcs,reports,stats,evidence,qualification:"Outward fixed-point intervals via BigInt, Machin pi, integer sqrt, alternating Taylor with remainder, asymptotic erfc with integration-by-parts remainder; finite [0,10] Gaussian absorption/emission on represented M19 inputs. RK4 reference is noncertifying. Full interval histories retained at N=256; all other histories regenerable. Displayed decimals are approximate, raw integers authoritative."}
}

const fs=require('node:fs'),path=require('node:path'); const d=JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/results.json'),'utf8')),p=JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/history_results.json'),'utf8'));const r=m21(d,p); console.log(JSON.stringify(r));
