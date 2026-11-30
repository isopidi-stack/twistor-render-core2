/* Connected Argon reference codec. node core.js */
function core(data){
const c=(a=0n,b=0n)=>[BigInt(a),BigInt(b)],add=(x,y)=>c(x[0]+y[0],x[1]+y[1]),neg=x=>c(-x[0],-x[1]),sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>c(x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]),cj=x=>c(x[0],-x[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],zero=x=>eq(x,c()),scale=(x,n)=>c(x[0]*n,x[1]*n),I=c(0,1);
const mv=(A,x)=>A.map(r=>r.reduce((s,v,j)=>add(s,mul(v,x[j])),c())),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),mm=(A,B)=>tr(tr(B).map(v=>mv(A,v))),H=A=>tr(A).map(r=>r.map(cj)),eye=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>c(i===j?1:0)));
const minor=(A,i,j)=>A.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j)),det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,j)=>add(s,mul(j%2?neg(x):x,det(minor(A,0,j)))),c()),adj=A=>A.map((r,i)=>r.map((_,j)=>{let x=det(minor(A,j,i));return (i+j)%2?neg(x):x}));
const J=eye(4).map((_,i)=>eye(4)[(i+2)%4]),pair=(x,y)=>x.reduce((s,v,i)=>add(s,mul(cj(v),y[(i+2)%4])),c()),form=(x,Q)=>x.reduce((s,v,i)=>add(s,mul(cj(v),mv(Q,x)[i])),c()),same=(x,y)=>x.some(v=>!zero(v))&&y.some(v=>!zero(v))&&x.every((v,i)=>x.every((w,j)=>eq(mul(v,y[j]),mul(w,y[i])))),ve=(x,y)=>x.every((v,i)=>eq(v,y[i]));
const check=(v,msg)=>{if(!v)throw Error(msg)},json=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?v.toString():v),dv=new DataView(new ArrayBuffer(8));
function dyad(x){dv.setFloat64(0,x);let u=dv.getBigUint64(0),k=Number((u>>52n)&2047n),n=(u&((1n<<52n)-1n))+(k?1n<<52n:0n);if(k===2047)throw Error("nonfinite");if(u>>63n)n=-n;let e=k?k-1075:-1074;if(n===0n)return [0n,0];while((n&1n)===0n){n>>=1n;e++}return [n,e]}
const input=data.histories[0],p0=input.Z.slice(2),orig=input.origin;
const shiftExp=Math.min(-6,...[...orig,...p0.flat()].map(x=>dyad(x)[1])),D=1n<<BigInt(-shiftExp);
function scaled(x){let [n,e]=dyad(x);return n<<BigInt(e-shiftExp)}
const base=orig.map(scaled),P=p0.map(x=>x.map(scaled)),step=D/16n,velocity=[D/64n,-D/128n,D/32n],grid=Array.from({length:25},(_,i)=>[i%5-2,Math.floor(i/5)-2]);
const state={schema:"ARGON_CONNECTED_REFERENCE_V1",denominator:D,baseCamera:base,clockStep:step,velocityPerTick:velocity,baseSpinor:P,grid,gridOffset:D/64n,sceneReference:"research/M19/results.json#geometry.scene",opticalModelReference:"research/M19/history_results.json#model",timeRange:[-60,60],phaseGenerator:{numerator:[3,4],denominator:5},phaseIsPhysicalWave:false};
// A finite event represented as integer Hermitian Xnum / D, and a homogeneous ray Z=[i Xnum pi, D pi].
function event(k){let n=BigInt(k);return [n*step,...base.map((x,i)=>x+n*velocity[i])]}
function X(v){let [t,x,y,z]=v;return [[c(t+z),c(x,-y)],[c(x,y),c(t-z)]]}
function enc(e,p){return [...mv(X(e),p).map(z=>mul(I,z)),...p.map(z=>scale(z,D))]}
function plane(e){return tr([enc(e,[c(1),c()]),enc(e,[c(),c(1)])])}
function decEvent(L){check(eq(L[2][0],c(D))&&eq(L[3][1],c(D))&&zero(L[2][1])&&zero(L[3][0]),"finite chart");let a=mul(neg(I),L[0][0]),b=mul(neg(I),L[0][1]),d=mul(neg(I),L[1][1]);check(a[1]===0n&&d[1]===0n&&eq(mul(neg(I),L[1][0]),cj(b)),"real event");check((a[0]+d[0])%2n===0n,"event parity");return [(a[0]+d[0])/2n,b[0],-b[1],(a[0]-d[0])/2n]}
function spin(g){return [P[0],add(P[1],c(BigInt(g[0])*state.gridOffset,BigInt(g[1])*state.gridOffset))]}
const sources=[[1,1,0,1],[2,3,0,1],[1,0,1,0],[0,1,0,1]].map(r=>r.map(x=>c(x))),Y=[I,I,c(1),c(1)];
const M=eye(4);M[2][0]=I;M[3][1]=c(0,-1);check(mm(mm(H(M),J),M).every((r,i)=>ve(r,J[i])),"SU22 shear");
function frame(S,Y){let h=S.map(s=>pair(Y,s));check(h.every(x=>!zero(x)),"reference");let C=S.map((s,i)=>s.map((_,j)=>mul(s[(j+2)%4],h.reduce((a,x,k)=>k===i?a:mul(a,x),c(1))))),B=adj(C),d=det(C);check(!zero(d),"frame rank");return {C,B,d,metric:mm(mm(H(B),J),B)}}
const frames=[frame(sources,Y),frame(sources.map(s=>mv(M,s)),mv(M,Y))],transition=mm(frames[1].C,frames[0].B);
state.references={sources,Y,secondFrameGenerator:M};
const pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);const lift=r=>pairs.map(([i,j])=>mul(r[i],r[j])),idx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
function phase(k){let q=c(1),v=k<0?c(3,-4):c(3,4);for(let i=0;i<Math.abs(k);i++)q=mul(q,v);return {numerator:q,denominator:5n**BigInt(Math.abs(k))}}
const counters={eventPlane:0,realEventRecovery:0,rayNull:0,incidence:0,relationalRecovery:0,transportedNull:0,frameTransitions:0,liftRecovery:0,temporalForward:0,temporalBackward:0,phaseNorm:0,phaseInverse:0,independentRayEventRecovery:0};
let snapshots=[],selected=[],prior=null;
for(let k=-60;k<=60;k++){
let e=event(k),L=plane(e);check(mm(mm(H(L),J),L).every(row=>row.every(zero)),"null event plane");counters.eventPlane++;
check(decEvent(L).every((v,i)=>v===e[i]),"event recovery");counters.realEventRecovery++;
// Two independently scaled incident rays suffice to recover the event chart, without a distinguished ray.
let a=[c(1,1),c(2,-1)],b=[c(2),c(-1,1)],W=tr([enc(e,a),enc(e,b)]),top=W.slice(0,2),bot=W.slice(2),num=mm(top,adj(bot)),den=det(bot);check(!zero(den),"two ray independence");
let x=X(e);for(let i=0;i<2;i++)for(let j=0;j<2;j++)check(eq(scale(num[i][j],D),mul(mul(I,x[i][j]),den)),"two-ray recovery");counters.independentRayEventRecovery++;
let ph=phase(k),phInv=phase(-k);check(eq(mul(ph.numerator,cj(ph.numerator)),c(ph.denominator**2n)),"phase norm");counters.phaseNorm++;check(eq(mul(ph.numerator,phInv.numerator),c(ph.denominator*phInv.denominator)),"phase inverse");counters.phaseInverse++;
let rays=[];
for(let g of grid){let p=spin(g),Z=enc(e,p);check(!p.every(zero)&&zero(pair(Z,Z)),"null ray");counters.rayNull++;check(ve(Z,mv(L,p)),"incidence");counters.incidence++;
let rs=frames.map(f=>mv(f.C,Z.map(cj)));
for(let j=0;j<2;j++){let f=frames[j],r=rs[j];check(same(Z,mv(f.B,r).map(cj)),"relational");counters.relationalRecovery++;check(zero(form(r,f.metric)),"metric");counters.transportedNull++;
let V=lift(r),pivot=r.findIndex(x=>!zero(x));check(same(r,Array.from({length:4},(_,i)=>V[idx(pivot,i)])),"lift");counters.liftRecovery++}
check(same(rs[1],mv(transition,rs[0])),"transition");counters.frameTransitions++;
if(prior){let delta=event(1).map((x,i)=>x-event(0)[i]),z0=prior.rays[rays.length].Z,inc=[...mv(X(delta),p).map(z=>mul(I,z)),c(),c()];check(ve(Z,z0.map((z,i)=>add(z,inc[i]))),"time forward");counters.temporalForward++;check(ve(z0,Z.map((z,i)=>sub(z,inc[i]))),"time back");counters.temporalBackward++}
rays.push({Z,relational:rs,lift:lift(rs[0])})}
let snapshot={tick:k,event:e,plane:L,phase:ph,rays};snapshots.push(snapshot);prior=snapshot;
if([-16,0,16].includes(k)){
let center=rays[12].Z,p=spin([0,0]),a=p[0],b=p[1],aa=mul(cj(a),a)[0],bb=mul(cj(b),b)[0],v=mul(cj(a),b),den=aa+bb,nums=[2n*v[0],2n*v[1],aa-bb],origin=e.slice(1).map(n=>Number(n)/Number(D)),dir=nums.map(n=>Number(n)/Number(den));
let originsExact=origin.every((x,i)=>scaled(x)===e[i+1]);
let errWitness=dir.map((x,i)=>{let [n,q]=dyad(x);let r=q<0?(n*den-(nums[i]<<BigInt(-q))):((n<<BigInt(q))*den-nums[i]);return {numerator:r<0n?-r:r,denominator:q<0?den<<BigInt(-q):den}});
check(originsExact,"selected camera origin rounded");selected.push({tick:k,camera:selected.length,pixel:input.pixel,origin,direction:dir,Z:center,exactEvent:e,exactDirection:{numerators:nums,denominator:den},directionErrorWitness:errWitness,originExactlyRepresented:originsExact})}
}
// A null line does not determine an event, even with both spinors.
let e=event(0),testp=[c(1),c()],e2=[e[0]+D,e[1],e[2],e[3]-D];check(ve(enc(e,testp),enc(e2,testp)),"null ray temporal ambiguity");
const shared={geometry:data.geometry.scene,width:data.geometry.width,length:data.geometry.length,model:"M19 source functions referenced by immutable parent commit"};
const recipe=json(state),baseBytes=json(shared).length,expandedRayBytes=json(snapshots.map(s=>({tick:s.tick,event:s.event,rays:s.rays.map(r=>r.Z)}))).length,expandedAllBytes=json(snapshots).length;
// Regenerate in reverse order via a separate direct evaluator of event and ray coordinates.
let replay=0;for(let k=60;k>=-60;k--){let e=event(k),q=snapshots[k+60];check(e.every((v,i)=>v===q.event[i]),"reverse event");for(let j=0;j<grid.length;j++){check(ve(enc(e,spin(grid[j])),q.rays[j].Z),"reverse replay");replay++}}
return {state,selected,counters,frames:snapshots.length,raysPerFrame:grid.length,reverseReplay:replay,sizes:{recipeBytes:recipe.length,sharedSceneBytes:baseBytes,expandedEventAndRayBytes:expandedRayBytes,expandedDerivedAllBytes:expandedAllBytes,sharedScenePlusRecipe:baseBytes+recipe.length,sharedScenePlusExpandedRay:baseBytes+expandedRayBytes},ambiguity:{sameTwistor:true,distinctEvents:[e,e2],spinor:testp},qualification:"Exact finite represented source-derived spinor, exact dyadic camera trajectory, fixed 48-source geometry. Frame time is real, two-spinor incidence is not quantum entanglement. Optional phase is a separate classical reversible rotation; not electromagnetic field phase. Compression is generated-model JSON byte comparison, not arbitrary video compression; shared scene is counted in both. Camera direction ratios rounded for M21 adapter, exact error witnesses retained; selected origins exact. No pixels rendered."}
}
const fs=require('node:fs'),path=require('node:path');const d=JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/results.json'),'utf8'));console.log(JSON.stringify(core(d),(_,v)=>typeof v==='bigint'?v.toString():v,2));
