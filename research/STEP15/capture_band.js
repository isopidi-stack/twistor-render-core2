"use strict";
function captureBand(data,a,S,B){
 const q=a.Q,z=q(0n),one=q(1n),r=x=>{if(!Number.isSafeInteger(x))throw Error("integer");return q(BigInt(x))},add=a.qa,sub=a.qs,mul=a.qm,cmp=a.qc;
 const min=(x,y)=>cmp(x,y)<=0?x:y,max=(x,y)=>cmp(x,y)>=0?x:y,abs=x=>x[0]<0n?q(-x[0],x[1]):x;
 if(data.schema!=="ARGON_STEP14_PRIVATE_KAN_V1"||data.atlas_sha256!=="c68406cacbfd657b9224a39157611194fd0e626ac4a401ca60a03e66508c4bc9"||data.patches.length!==56)throw Error("capture identity");
 let total=0,mismatch=0,verticalFailures=0,oblique=0,obliqueFailures=0,oracleFailures=0,disconnected=0,maxIntervals=0,patches=new Set(),all=[],thresholds=[10,25,50,100,200],within=thresholds.map(()=>0);
 for(let p of data.patches){
  if(patches.has(p.patch))throw Error("duplicate patch");patches.add(p.patch);
  const sc=p.scale.map(x=>q(BigInt(x[0]),BigInt(x[1])));if(sc.some(x=>cmp(x,z)<=0))throw Error("scales");
  const sp=(ks,ws,k,w)=>({knots:ks.map(x=>mul(x,k)),weights:ws.map(x=>mul(q(BigInt(x),512n),w))});
  const ki=[-2,-1,0,1,2].map(x=>q(BigInt(x),2n)),ko=[-2,-1,0,1,2].map(x=>q(3n*BigInt(x),4n));
  const M=S.model({base:[z,z,z],nodes:p.inner.map((w,j)=>({u:sp(ki,w[0],sc[0],one),v:sp(ki,w[1],sc[1],one),outer:sp(ko,p.outer[j],one,sc[2])}))});
  let obs=p.observations.map(row=>row.map(r)),lo=null,hi=null,umin=null,umax=null,vmin=null,vmax=null;
  for(let [u,v,h,rho] of obs){
   let f=S.evaluate(M,u,v),g=sub(h,f);total++;if(a.round(f)+rho[0]!==h[0])mismatch++;
   lo=lo===null?g:min(lo,g);hi=hi===null?g:max(hi,g);
   umin=umin===null?u:min(umin,u);umax=umax===null?u:max(umax,u);vmin=vmin===null?v:min(vmin,v);vmax=vmax===null?v:max(vmax,v);
   let e=abs(g);all.push(Number(e[0])/Number(e[1])/100);thresholds.forEach((t,i)=>{if(cmp(e,r(t))<=0)within[i]++});
  }
  const uvBox=[[umin,umax],[vmin,vmax]];
  // Check every recorded vertical ray using exact residual extrema, not a sensor error envelope.
  for(let [u,v,h] of obs){
   const f=S.evaluate(M,u,v),top=add(max(h,add(f,hi)),one),bottom=sub(min(h,add(f,lo)),one);
   const input={model:M,origin:[u,v,top],direction:[z,z,r(-1)],domain:[z,sub(top,bottom)],uvBox};
   let result=B.solve(input,lo,hi);
   if(result.intervals.length!==1||!B.contains(result,sub(top,h)))verticalFailures++;
  }
  // Wide local oblique/parallel controls through one recorded point per patch. Not camera rays.
  const sample=obs[Math.floor(obs.length/2)].slice(0,3),t=r(400);
  for(let d of [[one,z,z],[one,one,one],[q(1n,3n),q(-1n,2n),one]]){
   const input={model:M,origin:sample.map((x,i)=>sub(x,mul(t,d[i]))),direction:d,domain:[z,r(800)],uvBox};
   const A=B.solve(input,lo,hi),C=B.boundaryReference(input,lo,hi);oblique++;
   if(!B.contains(A,t))obliqueFailures++;
   if(a.stringify(A)!==a.stringify(C))oracleFailures++;
   if(A.intervals.length>1)disconnected++;maxIntervals=Math.max(maxIntervals,A.intervals.length);
  }
 }
 if(total!==12713)throw Error("observation count");
 all.sort((x,y)=>x-y);
 return {patches:patches.size,vertical_queries:total,rounded_height_mismatches:mismatch,vertical_band_failures:verticalFailures,wide_oblique_controls:oblique,wide_oblique_failures:obliqueFailures,boundary_reference_mismatches:oracleFailures,disconnected_wide_oblique_sets:disconnected,max_wide_oblique_intervals:maxIntervals,absolute_unrounded_height_mm:{median:all[Math.ceil(total*.5)-1],p90:all[Math.ceil(total*.9)-1],p99:all[Math.ceil(total*.99)-1],max:all.at(-1)},fixed_symmetric_band_counts:thresholds.map((x,i)=>({mm:x/100,count:within[i]})),scope:"In-sample model residual extrema; no physical coverage or sensor uncertainty bound. Rectangular UV extent, all-view historical fit; local diagnostic rays, not camera novel views."};
}
if(require.main===module){
const fs=require("node:fs"),crypto=require("node:crypto"),a=require("../../engine/argon.js").engine(),S=require("../STEP14/surface.js").createSurface(a),B=require("./band.js").createBand(a,S);
if(process.argv.length!==4)throw Error("Usage: node capture_band.js private.json report.json");
const raw=fs.readFileSync(process.argv[2]),hash=crypto.createHash("sha256").update(raw).digest("hex");
if(hash!=="259adc6248033f970e993c36824b6667d517a2fd2b6943837ee5b5241056697f")throw Error("unexpected private export identity");
const report={...captureBand(JSON.parse(raw.toString("utf8")),a,S,B),input_sha256:hash};
fs.writeFileSync(process.argv[3],JSON.stringify(report,null,2)+"\n",{flag:"wx"});console.log(JSON.stringify(report,null,2));
if(report.rounded_height_mismatches||report.vertical_band_failures||report.wide_oblique_failures||report.boundary_reference_mismatches)process.exitCode=1;
}
module.exports={captureBand};
