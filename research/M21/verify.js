/* M21 independent-formula verification; node verify.js */
function verifyM21(data,prior,summary,evidence){
const P=256n,F=1n<<P,Z=[0n,0n],O=[F,F],I=n=>[BigInt(n)*F,BigInt(n)*F],pt=x=>[x,x];
const floor=(a,b)=>{if(b<=0n)throw Error("bad denominator");return a>=0n?a/b:-((-a+b-1n)/b)},ceil=(a,b)=>-floor(-a,b),min=a=>a.reduce((u,v)=>u<v?u:v),max=a=>a.reduce((u,v)=>u>v?u:v);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(a,b){let v=a.flatMap(x=>b.map(y=>x*y));return [floor(min(v),F),ceil(max(v),F)]}
function div(a,b){if(b[0]<=0n)throw Error("division");let l=a.flatMap(x=>b.map(y=>floor(x*F,y))),u=a.flatMap(x=>b.map(y=>ceil(x*F,y)));return [min(l),max(u)]}
const absI=a=>a[0]>=0n?a:a[1]<=0n?neg(a):[0n,max([-a[0],a[1]])],sq=a=>mul(absI(a),absI(a)),nonneg=a=>[max([0n,a[0]]),max([0n,a[1]])],sum=a=>a.reduce(add,Z),inter=(a,b)=>max([a[0],b[0]])<=min([a[1],b[1]]),contains=(a,b)=>a[0]<=b[0]&&a[1]>=b[1],raw=a=>a.map(String),num=x=>Number(x)/2**Number(P),width=a=>num(a[1]-a[0]),lift=a=>a.map(x=>BigInt(x)<<(P-BigInt(summary.gridBits)));
const dv=new DataView(new ArrayBuffer(8));function from(x){dv.setFloat64(0,x);let b=dv.getBigUint64(0),k=Number((b>>52n)&2047n),n=(b&((1n<<52n)-1n))+(k?1n<<52n:0n);if(k===2047)throw Error("nonfinite");if(b>>63n)n=-n;let e=BigInt(k?k-1075:-1074)+P;return e>=0n?pt(n<<e):[floor(n,1n<<-e),ceil(n,1n<<-e)]}
function root(n){if(n<0n)throw Error("sqrt");if(n===0n)return 0n;let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)>>1n;if(m*m<=n)a=m;else b=m}return a}
function sqrt(a){let l=root(a[0]*F),u=root(a[1]*F);return [l,u*u===a[1]*F?u:u+1n]}
function atan(q){let s=Z,t=div(O,I(q));for(let n=0;n<300;n++){let v=div(t,I(2*n+1));s=n%2?sub(s,v):add(s,v);t=div(t,I(q*q));if(n>=100&&t[1]<=4n||n===299){let next=div(t,I(2*n+3));return n%2?add(s,[0n,next[1]]):add(s,[-next[1],0n])}}throw Error("atan")}
const pi=mul(I(4),add(atan(2),atan(3))),sp=sqrt(pi);
function expP(x){if(x<0n)throw Error("exp sign");if(x===0n)return O;if(x>=P*F)return [0n,1n];let a=pt(x),k=0;while(a[1]>F/2n){a=[floor(a[0],2n),ceil(a[1],2n)];k++}let s=O,t=O;for(let n=1;n<=90;n++){t=div(mul(t,a),I(n));s=add(s,t)}let next=div(mul(t,a),I(91));s=add(s,[0n,2n*next[1]]);let y=div(O,s);for(let j=0;j<k;j++)y=sq(y);return y}
function expN(a){return [expP(a[1])[0],expP(a[0])[1]]}
function erfP(x){if(x===0n)return Z;if(x<0n)return neg(erfP(-x));let a=pt(x),x2=sq(a);if(x>=8n*F){let e=expN(x2),upper=div(e,mul(sp,a)),lower=div(mul(mul(I(2),a),e),mul(sp,add(mul(I(2),x2),O)));return sub(O,[lower[0],upper[1]])}
let t=a,s=t;for(let n=1;n<=256;n++){t=div(mul(mul(I(2),x2),t),I(2*n+1));s=add(s,t);if(n>=128&&t[1]<=2n||n===256){let next=div(mul(mul(I(2),x2),t),I(2*n+3));s=add(s,[0n,2n*next[1]]);return mul(div(I(2),sp),mul(expN(x2),s))}}throw Error("series")}
function erf(a){return [erfP(a[0])[0],erfP(a[1])[1]]}
let functionChecks=[];for(let row of summary.functions){let x=from(row.x),e=expN(x),f=erf(x),c=sub(O,f);let rec={x:row.x,expOverlap:inter(e,lift(row.raw.exp)),erfOverlap:inter(f,lift(row.raw.erf)),erfcOverlap:inter(c,lift(row.raw.erfc)),independentErfcWidth:width(c)};if(!rec.expOverlap||!rec.erfOverlap||!rec.erfcOverlap)throw Error("function enclosure disagreement");functionChecks.push(rec)}
if(!inter(pi,lift(summary.pi)))throw Error("pi disagreement");
const dot=(a,b)=>sum(a.map((x,i)=>mul(x,b[i]))),vm=(a,b)=>a.map((x,i)=>sub(x,b[i])),iv=div(O,sq(from(data.geometry.width))),lv=div(O,sq(from(data.geometry.length))),dvM=sub(lv,iv);
if(dvM[1]>=0n)throw Error("expected negative metric correction");
let fullDepth=[],replay=[],checks={depthIntervals:0,operatorIntervals:0,groupColors:0,emissionEnclosureOverlap:0};
for(let k=0;k<48;k++){let a=prior.model.sourceFunctions[k],b=prior.model.sourceFunctions[k%2];if(a.length!==3||a.some((x,i)=>x!==b[i]||x<0||!Number.isFinite(x)))throw Error("color model");checks.groupColors++}
for(let H of data.histories){let d=H.direction.map(from),o=H.origin.map(from),tau=[];
for(let s of data.geometry.scene){let a=s.a.map(from),v=vm(o,s.o.map(from)),pd=add(iv,mul(dvM,dot(a,a)));if(pd[0]<=0n)throw Error("metric");
const metric=(a1,b1)=>add(mul(iv,dot(a1,b1)),mul(dvM,mul(dot(a1,a),dot(b1,a))));
let A=metric(d,d),B=metric(d,v),C=nonneg(sub(metric(v,v),div(sq(B),A))),p=neg(div(B,A)),r=sqrt(div(A,I(2))),fac=mul(mul(I(3),expN(div(C,I(2)))),sqrt(div(pi,mul(I(2),A))));
let fa=erf(mul(r,neg(p))),fb=erf(mul(r,sub(I(10),p)));tau.push(nonneg(mul(fac,sub(fb,fa))))}
let T=expN(sum(tau)),ev=evidence.find(x=>x.camera===H.camera),old=lift(ev.physical[0]);if(!inter(T,old))throw Error("T disagreement");
fullDepth.push({camera:H.camera,transmittance:raw(T),transmittanceWidth:width(T),insideOriginal:contains(old,T),overlapsOriginal:inter(T,old),historicalRK4Difference:num((T[0]+T[1])/2n)-prior.evidence.find(x=>x.camera===H.camera).odeReference[0]});
let state=[O,Z,Z,Z],mix=[O,Z,Z,Z],tt=Z;const compose=(a,b)=>[mul(a[0],b[0]),...a.slice(1).map((x,i)=>add(x,mul(a[0],b[i+1])))];
for(let cell of ev.cells){let ts=cell.depths.map(lift),phys=cell.physical.map(lift),m=cell.mixture.map(lift);for(let v of ts){if(v[0]<0n||v[0]>v[1])throw Error("depth interval");checks.depthIntervals++}for(let v of [...phys,...m]){if(v[0]<0n||v[0]>v[1])throw Error("operator interval");checks.operatorIntervals++}
let A=sum(ts.filter((_,i)=>i%2===0)),B=sum(ts.filter((_,i)=>i%2===1)),total=add(A,B);tt=add(tt,total);
let t=expN(total);if(!inter(t,phys[0]))throw Error("cell T");
let bnd=mul(sub(O,t),[0n,min([A[1],B[1]])]);
if(total[0]>0n){let sharper=mul(sub(O,t),div(mul(A,B),total));bnd[1]=min([bnd[1],sharper[1]])}
for(let j=0;j<3;j++){let s=from(prior.model.sourceFunctions[0][j]),r=from(prior.model.sourceFunctions[1][j]),delta=absI(sub(s,r)),err=mul(delta,bnd),alt=add(m[j+1],[-err[1],err[1]]);if(!inter(alt,phys[j+1]))throw Error("local model enclosure disagreement");checks.emissionEnclosureOverlap++}
state=compose(state,phys);mix=compose(mix,m)}
let ph=ev.physical.map(lift),mi=ev.mixture.map(lift);if(!inter(state[0],ph[0])||!inter(mix[0],mi[0]))throw Error("global T replay");for(let j=1;j<4;j++){if(!contains(ph[j],state[j])||!contains(mi[j],mix[j]))throw Error("replay E")}
replay.push({camera:H.camera,intervals:ev.cells.length,emissionReplayContained:true,mixtureReplayContained:true,globalTransmittanceOverlap:true,independentTotalDepthOverlap:inter(expN(tt),T)});
}
return {gridBits:Number(P),piOverlap:true,functionChecks,fullDepth,replay,checks,qualification:"Separate 256-bit fixed-point algorithm: atan(1/2)+atan(1/3), positive exp series + reciprocal, positive erf series with geometric tail and Mills bounds; complete Gaussian depth via C=delta^TQdelta-B²/A, no interval subdivision. Replay uses archived 192-bit interval endpoints lifted exactly; not independent external audit. RK4 discrepancies remain noncertifying."}
}
const fs=require('node:fs'),path=require('node:path'),read=p=>JSON.parse(fs.readFileSync(path.join(__dirname,p),'utf8')); console.log(JSON.stringify(verifyM21(read('../M19/results.json'),read('../M19/history_results.json'),read('results.json'),[0,1,2].map(i=>read('history_'+i+'.json'))),null,2));
