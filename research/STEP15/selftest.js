"use strict";
function testBand(engine,createSurface,createBand){
 const a=engine(),S=createSurface(a),B=createBand(a,S),q=a.Q,r=x=>q(BigInt(x)),v=(...xs)=>xs.map(r),z=r(0);
 const eq=(x,y)=>a.stringify(x)===a.stringify(y);
 let counts={};function ok(x,k){if(!x)throw Error(k);counts[k]=(counts[k]||0)+1}
 const plane={base:v(0,0,0),nodes:[]},box=[v(-10,10),v(-10,10)];
 const I=(m,o,d,dom=v(0,4),uvBox=box)=>({model:m,origin:v(...o),direction:v(...d),domain:dom,uvBox});
 ok(eq(B.solve(I(plane,[0,0,-2],[0,0,1]),r(-1),r(1)).intervals,[v(1,3)]),"vertical");
 ok(eq(B.solve(I(plane,[0,0,0],[1,0,0]),z,z).intervals,[v(0,4)]),"coincident");
 ok(eq(B.solve(I(plane,[0,0,2],[1,0,0]),r(-1),r(1)).intervals,[]),"parallel miss");
 ok(eq(B.solve(I(plane,[0,0,0],[1,0,0],v(0,4),[v(1,2),v(-1,1)]),z,z).intervals,[v(1,2)]),"chart clip");
 ok(B.solve(I(plane,[0,0,0],[1,0,0],v(0,4),[v(-4,-2),v(-1,1)]),z,z).domain===null,"empty clip");
 ok(eq(B.solve(I(plane,[0,0,-2],[0,0,1],v(2,2)),z,z).intervals,[v(2,2)]),"point domain");
 ok(eq(B.solve(I(plane,[0,0,-2],[0,0,1]),z,z).intervals,[v(2,2)]),"zero width");
 let rejected=false;try{B.solve(I(plane,[0,0,0],[1,0,0]),r(1),r(-1))}catch(e){rejected=true}ok(rejected,"inverted rejection");
 const spl=(k,w)=>({knots:k.map(r),weights:w.map(r)}),flat=spl([-2,2],[0,0]),id=spl([-2,2],[-2,2]),abs=spl([-2,0,2],[2,0,2]);
 const cusp={base:v(0,0,0),nodes:[{u:id,v:flat,outer:abs}]};
 ok(eq(B.solve(I(cusp,[-2,0,1],[1,0,0]),q(-1n,2n),q(1n,2n)).intervals,[[q(1n,2n),q(3n,2n)],[q(5n,2n),q(7n,2n)]]),"disconnected bands");
 let seed=1515;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%9-4};
 for(let i=0;i<256;i++){
  const m={base:v(rnd(),rnd(),rnd()),nodes:Array.from({length:i%4},()=>({u:spl([-2,0,2],[rnd(),rnd(),rnd()]),v:spl([-2,0,2],[rnd(),rnd(),rnd()]),outer:spl([-3,0,3],[rnd(),rnd(),rnd()])}))};
  let o=[rnd(),rnd(),rnd()],d=[rnd(),rnd(),rnd()];if(d.every(x=>x===0))d[2]=1;
  let [l,h]=[rnd(),rnd()].sort((x,y)=>x-y),input=I(m,o,d);
  const A=B.solve(input,r(l),r(h)),C=B.boundaryReference(input,r(l),r(h));
  ok(eq(A,C),"boundary oracle parity");
  let M=S.model(m);for(let j=0;j<=16;j++){let t=q(BigInt(j),4n),p=input.origin.map((x,k)=>a.qa(x,a.qm(input.direction[k],t))),g=a.qs(p[2],S.evaluate(M,p[0],p[1]));
   let inside=a.qc(p[0],box[0][0])>=0&&a.qc(p[0],box[0][1])<=0&&a.qc(p[1],box[1][0])>=0&&a.qc(p[1],box[1][1])<=0&&a.qc(g,r(l))>=0&&a.qc(g,r(h))<=0;
   ok(B.contains(A,t)===inside,"point membership");
  }
 }
 return {total:Object.values(counts).reduce((x,y)=>x+y,0),counts,scope:"Exact rational model-band preimage; alternate offset-surface solver shares Step14 graph implementation; finite synthetic controls, not independent physical bounds."};
}
if(require.main===module)console.log(JSON.stringify(testBand(require("../../engine/argon.js").engine,require("../STEP14/surface.js").createSurface,require("./band.js").createBand),null,2));
module.exports={testBand};
