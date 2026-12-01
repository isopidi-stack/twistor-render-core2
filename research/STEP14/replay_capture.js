"use strict";
const fs=require("node:fs"),crypto=require("node:crypto");
const {engine}=require("../../engine/argon.js"),{createSurface}=require("./surface.js");
function replay(data,a,S){
 const q=a.Q,z=q(0n),one=q(1n),r=x=>{if(!Number.isSafeInteger(x))throw Error("integer");return q(BigInt(x))};
 const add=a.qa,sub=a.qs,mul=a.qm,cmp=a.qc;
 if(data.schema!=="ARGON_STEP14_PRIVATE_KAN_V1"||data.atlas_sha256!=="c68406cacbfd657b9224a39157611194fd0e626ac4a401ca60a03e66508c4bc9"||data.patches.length!==56)throw Error("capture identity");
 let count=0,mismatch=0,unexpected=0,patchIDs=new Set(),maxBranches=0,obliqueChecks=0,obliqueFailures=0;
 for(let p of data.patches){
  if(patchIDs.has(p.patch))throw Error("duplicate patch");patchIDs.add(p.patch);
  let scales=p.scale.map(x=>q(BigInt(x[0]),BigInt(x[1])));if(scales.some(x=>cmp(x,z)<=0))throw Error("scales");
  const sp=(knots,weights,ks,ws)=>({knots:knots.map(k=>mul(k,ks)),weights:weights.map(w=>mul(q(BigInt(w),512n),ws))});
  let inner=[-2,-1,0,1,2].map(x=>q(BigInt(x),2n)),outer=[-2,-1,0,1,2].map(x=>q(3n*BigInt(x),4n));
  let M=S.model({base:[z,z,z],nodes:p.inner.map((w,j)=>({u:sp(inner,w[0],scales[0],one),v:sp(inner,w[1],scales[1],one),outer:sp(outer,p.outer[j],one,scales[2])}))});
  let lo=z,hi=z;for(let n of M.nodes){let sorted=n.outer.weights.slice().sort(cmp);lo=add(lo,sorted[0]);hi=add(hi,sorted.at(-1))}
  let top=add(hi,one),bottom=sub(lo,one);
  // Rectangular observed UV extent is ONLY a diagnostic domain, not established surface coverage.
  let us=p.observations.map(row=>r(row[0])).sort(cmp),vs=p.observations.map(row=>r(row[1])).sort(cmp),uvBox=[[us[0],us.at(-1)],[vs[0],vs.at(-1)]];
  for(let [u,v,h,res] of p.observations){
   u=r(u);v=r(v);h=r(h);res=r(res);count++;
   const out=S.solve({model:M,origin:[u,v,top],direction:[z,z,q(-1n)],domain:[z,sub(top,bottom)],uvBox});
   if(out.roots.length!==1||out.coincident.length){unexpected++;continue}
   const height=sub(top,out.roots[0]);
   if(a.round(height)+res[0]!==h[0])mismatch++;
  }
  // Oblique controls through an already represented graph point: consistency, not novel-view prediction.
  let row=p.observations[Math.floor(p.observations.length/2)],u=r(row[0]),v=r(row[1]),h=S.evaluate(M,u,v),t=one;
  let d=[q(1n,3n),q(-1n,2n),q(1n)],o=[sub(u,d[0]),sub(v,d[1]),sub(h,d[2])];
  let out=S.solve({model:M,origin:o,direction:d,domain:[z,q(2n)],uvBox});
  maxBranches=Math.max(maxBranches,out.breakpoints.length);obliqueChecks++;
  if(!out.roots.some(s=>a.qe(s,t))&&!out.coincident.some(([l,h])=>cmp(l,t)<=0&&cmp(t,h)<=0))obliqueFailures++;
 }
 if(count!==12713)throw Error("observation count");
 return {active_patches:patchIDs.size,vertical_queries:count,height_replay_mismatches:mismatch,unexpected_vertical_root_sets:unexpected,oblique_controls:obliqueChecks,oblique_control_failures:obliqueFailures,max_oblique_breakpoints:maxBranches,scope:"Exact local learned graph replay in original local integer units; includes original height residual. All-view atlas, no heldout geometry, no physical surface or uncertainty proof, no rendering."};
}
if(require.main===module){
 if(process.argv.length!==4)throw Error("Usage: node replay_capture.js private.json report.json");
 const b=fs.readFileSync(process.argv[2]),a=engine(),r=replay(JSON.parse(b.toString("utf8")),a,createSurface(a));
 r.input_sha256=crypto.createHash("sha256").update(b).digest("hex");
 fs.writeFileSync(process.argv[3],JSON.stringify(r,null,2)+"\n",{flag:"wx"});console.log(JSON.stringify(r,null,2));
 if(r.height_replay_mismatches||r.unexpected_vertical_root_sets||r.oblique_control_failures)process.exitCode=1;
}
module.exports={replay};
