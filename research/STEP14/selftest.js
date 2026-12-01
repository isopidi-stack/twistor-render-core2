"use strict";
function testSurface(engine,create){
const a=engine(),S=create(a),q=a.Q,z=q(0n),one=q(1n),r=x=>q(BigInt(x)),v=(...x)=>x.map(r);
let count=0,counts={};const check=(b,k)=>{if(!b)throw Error(k);counts[k]=(counts[k]||0)+1;count++},eq=(x,y)=>a.stringify(x)===a.stringify(y);
const spl=(k,w)=>({knots:k.map(r),weights:w.map(r)}),flat=spl([-1,1],[0,0]),id=spl([-2,2],[-2,2]),abs=spl([-2,0,2],[2,0,2]);
const m=(base,nodes=[])=>({base:v(...base),nodes});
const box=[v(-10,10),v(-10,10)],sol=(model,o,d,domain=v(0,4),uvBox=box)=>S.solve({model,origin:v(...o),direction:v(...d),domain,uvBox});
check(eq(sol(m([0,0,0]),[0,0,2],[0,0,-1]).roots,[r(2)]),"plane");
check(eq(sol(m([0,0,0]),[0,0,1],[1,0,0]).roots,[]),"parallel miss");
check(eq(sol(m([0,0,0]),[0,0,0],[1,0,0]).coincident,[[z,r(4)]]),"coincident");
check(eq(sol(m([0,0,0]),[0,0,0],[1,0,0],v(0,4),[v(1,2),v(-1,1)]).coincident,[v(1,2)]),"clip");
check(sol(m([0,0,0]),[0,0,0],[1,0,0],v(0,4),[v(-4,-2),v(-1,1)]).domain===null,"empty clip");
check(eq(sol(m([0,0,0]),[0,0,0],[1,0,0],v(1,1)).roots,[one]),"point domain");
let model=m([0,0,0],[{u:id,v:flat,outer:abs}]);
check(eq(sol(model,[-2,0,1],[1,0,0]).roots,[one,r(3)]),"outer break multi-hit");
check(eq(sol(model,[-2,0,0],[1,0,0]).roots,[r(2)]),"knot tangent");
let model2=m([0,0,0],[{u:spl([-2,0,2],[2,0,2]),v:flat,outer:id}]);
check(eq(sol(model2,[-2,0,1],[1,0,0]).roots,[one,r(3)]),"inner break multi-hit");
check(eq(sol(model,[0,0,2],[1,0,0]).coincident,[v(2,4)]),"clamped tail");
check(eq(sol(model,[0,0,0],[1,0,1]).coincident,[v(0,2)]),"partial coincidence");
const X=a.event(v(0,0,0)),pi=[a.C(one),a.C()];
const world=S.worldQuery({anchor:v(0,0,3),quaternion:v(1,2,3,4),event:X,spinor:pi,model:m([0,0,0]),domain:v(0,6),uvBox:box});
check(world.hits.length===1&&eq(world.hits[0].s,r(3))&&eq(world.hits[0].xyz,v(0,0,3)),"rational frame incidence");
// independent branch enumeration for one hidden node. Each clamped spline has affine branches.
function branches(sp){let k=sp.knots,w=sp.weights,b=[[null,k[0],z,w[0]]];for(let i=0;i+1<k.length;i++){let slope=a.qd(a.qs(w[i+1],w[i]),a.qs(k[i+1],k[i]));b.push([k[i],k[i+1],slope,a.qs(w[i],a.qm(slope,k[i]))])}b.push([k.at(-1),null,z,w.at(-1)]);return b}
function oracle(M,o,d){
 let hits=[],segments=[],n=M.nodes[0];
 const plus=a.qa,minus=a.qs,times=a.qm,divide=a.qd,cmp=a.qc;
 function impose(interval,offset,slope,lo,hi){let [l,h]=interval;
  for(let [bound,sgn] of [[lo,1],[hi,-1]]){if(bound===null)continue;let c=cmp(slope,z)*sgn;if(c===0){if(cmp(offset,bound)*sgn<0)return null;continue}
   let k=divide(minus(bound,offset),slope);if(c>0&&cmp(k,l)>0)l=k;if(c<0&&cmp(k,h)<0)h=k
  }return cmp(l,h)<=0?[l,h]:null}
 for(let U of branches(n.u))for(let V of branches(n.v))for(let T of branches(n.outer)){
   let I=impose(v(0,4),o[0],d[0],U[0],U[1]);if(!I)continue;I=impose(I,o[1],d[1],V[0],V[1]);if(!I)continue;
   let b=plus(plus(times(U[2],o[0]),U[3]),plus(times(V[2],o[1]),V[3])),s=plus(times(U[2],d[0]),times(V[2],d[1]));
   I=impose(I,b,s,T[0],T[1]);if(!I)continue;
   let h0=plus(M.base[0],plus(times(M.base[1],o[0]),times(M.base[2],o[1]))),h1=plus(times(M.base[1],d[0]),times(M.base[2],d[1]));
   let e0=minus(o[2],plus(h0,plus(times(T[2],b),T[3]))),e1=minus(d[2],plus(h1,times(T[2],s)));
   if(cmp(e1,z)===0){if(cmp(e0,z)===0){if(cmp(I[0],I[1])===0)hits.push(I[0]);else segments.push(I)}}
   else{let t=divide(minus(z,e0),e1);if(cmp(I[0],t)<=0&&cmp(t,I[1])<=0)hits.push(t)}
 }
 segments.sort((x,y)=>a.qc(x[0],y[0]));let merged=[];for(let I of segments){let last=merged.at(-1);if(last&&a.qc(last[1],I[0])>=0){if(a.qc(last[1],I[1])<0)last[1]=I[1]}else merged.push(I)}
 hits.sort(a.qc);hits=hits.filter((x,i,b)=>(i===0||!a.qe(x,b[i-1]))&&!merged.some(([l,h])=>a.qc(l,x)<=0&&a.qc(x,h)<=0));
 return {roots:hits,coincident:merged};
}
let seed=42;const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%7-3};
for(let i=0;i<128;i++){
 let M=m([rand(),rand(),rand()],[{u:spl([-2,0,2],[rand(),rand(),rand()]),v:spl([-2,0,2],[rand(),rand(),rand()]),outer:spl([-3,0,3],[rand(),rand(),rand()])}]),o=v(rand(),rand(),rand()),d=v(rand(),rand(),rand());
 if(d.every(x=>a.qe(x,z)))d[2]=one;
 let out=S.solve({model:M,origin:o,direction:d,domain:v(0,4),uvBox:[v(-20,20),v(-20,20)]}),ref=oracle(M,o,d);
 check(eq(out.roots,ref.roots)&&eq(out.coincident,ref.coincident),"branch oracle parity");
 for(let s of out.roots){let p=o.map((x,j)=>a.qa(x,a.qm(d[j],s)));check(a.qe(p[2],S.evaluate(S.model(M),p[0],p[1])),"exact root substitution")}
}
return {total:count,counts,scope:"Exact represented rational piecewise-affine graphs, finite closed ray domain, clamped spline model. Synthetic controls; independent branch enumeration for one hidden node. No fit to real capture or physical uncertainty proof."};
}
if(require.main===module)console.log(JSON.stringify(testSurface(require("../../engine/argon.js").engine,require("./surface.js").createSurface),null,2));
module.exports={testSurface};
