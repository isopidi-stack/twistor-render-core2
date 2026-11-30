/* Independent exact decoder; node decode.js <tick> */
function decode(recipe,k){
const B=x=>BigInt(x),c=(a=0n,b=0n)=>[B(a),B(b)],plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],times=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],conj=a=>[a[0],-a[1]],j=a=>[-a[1],a[0]],sc=(a,n)=>a.map(v=>v*n),dot=(a,b)=>a.reduce((s,v,i)=>plus(s,times(v,b[i])),c()),mv=(A,x)=>A.map(r=>dot(r,x)),h=(x,y)=>dot(x.map(conj),[y[2],y[3],y[0],y[1]]);
if(recipe.schema!=="ARGON_CONNECTED_REFERENCE_V1"||!Number.isSafeInteger(k)||k<recipe.timeRange[0]||k>recipe.timeRange[1])throw Error("invalid timeline request");
let D=B(recipe.denominator),n=B(k);if(D<=0n)throw Error("denominator");
let t=n*B(recipe.clockStep),[x,y,z]=recipe.baseCamera.map((v,i)=>B(v)+n*B(recipe.velocityPerTick[i])),event=[t,x,y,z],p0=recipe.baseSpinor.map(v=>v.map(B)),o=B(recipe.gridOffset);
function enc(p){let [a,b]=p;return [j(plus(sc(a,t+z),times(c(x,-y),b))),j(plus(times(c(x,y),a),sc(b,t-z))),sc(a,D),sc(b,D)]}
let plane=Array.from({length:4},(_,i)=>[enc([c(1),c()])[i],enc([c(),c(1)])[i]]);
let S=recipe.references.sources.map(v=>v.map(w=>w.map(B))),Y=recipe.references.Y.map(v=>v.map(B)),M=recipe.references.secondFrameGenerator.map(r=>r.map(v=>v.map(B)));
function relation(Z,S,Y){let hs=S.map(s=>h(Y,s));return S.map((s,i)=>times(h(Z,s),hs.reduce((p,v,j)=>i===j?p:times(p,v),c(1))))}
let S2=S.map(s=>mv(M,s)),Y2=mv(M,Y);
let rays=recipe.grid.map(([a,b])=>{let Z=enc([p0[0],plus(p0[1],c(B(a)*o,B(b)*o))]),relational=[relation(Z,S,Y),relation(Z,S2,Y2)],r=relational[0],lift=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)lift.push(times(r[i],r[j]));return {Z,relational,lift}});
let [u,v]=recipe.phaseGenerator.numerator.map(B),base=k<0?c(u,-v):c(u,v),q=c(1),m=Math.abs(k);
while(m){if(m%2)q=times(q,base);base=times(base,base);m=Math.floor(m/2)}
let phase={numerator:q,denominator:B(recipe.phaseGenerator.denominator)**B(Math.abs(k))};
return {tick:k,event,plane,phase,rays}
}
if(require.main===module){const r=require('./results.json');console.log(JSON.stringify(decode(r.state,Number(process.argv[2]||0)),(_,v)=>typeof v==='bigint'?v.toString():v,2));}module.exports={decode};
