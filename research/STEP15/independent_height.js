"use strict";
// Independent direct rational evaluator: no Argon or Step14/15 imports.
function audit(data){
const q=(n,d=1n)=>{if(d<0n){n=-n;d=-d}if(d===0n)throw Error("zero denominator");let x=n<0n?-n:n,y=d;while(y){[x,y]=[y,x%y]}return [n/x,d/x]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>a[0]*b[1]<b[0]*a[1]?-1:a[0]*b[1]>b[0]*a[1]?1:0,abs=a=>[a[0]<0n?-a[0]:a[0],a[1]],num=a=>Number(a[0])/Number(a[1]);
function round(a){let n=a[0]<0n?-a[0]:a[0],d=a[1],v=n/d,r=n%d;if(r*2n>d||r*2n===d&&v%2n===1n)v++;return a[0]<0n?-v:v}
function sp(x,k,w){if(cmp(x,k[0])<=0)return w[0];if(cmp(x,k[4])>=0)return w[4];let i=1;while(cmp(x,k[i])>0)i++;return add(w[i-1],mul(div(sub(x,k[i-1]),sub(k[i],k[i-1])),sub(w[i],w[i-1])))}
let all=[],pm=[],n=0,mismatch=0,dup=0,conflict=0,zero=0,patchIds=new Set(),max=[0n,1n],thresholds=[10,25,50,100,200],within=thresholds.map(()=>0),sum2=0;
if(data.schema!=="ARGON_STEP14_PRIVATE_KAN_V1"||data.atlas_sha256!=="c68406cacbfd657b9224a39157611194fd0e626ac4a401ca60a03e66508c4bc9")throw Error("schema or atlas identity");
for(let p of data.patches){if(patchIds.has(p.patch))throw Error("duplicate patch");patchIds.add(p.patch);let scale=p.scale.map(x=>q(BigInt(x[0]),BigInt(x[1]))),ki=[-2,-1,0,1,2].map(x=>q(BigInt(x),2n)),ko=[-2,-1,0,1,2].map(x=>q(3n*BigInt(x),4n)),weights=p.inner.map((w,j)=>[...w.map(x=>x.map(v=>q(BigInt(v),512n))),p.outer[j].map(v=>q(BigInt(v),512n))]);let mx=[0n,1n],uv=new Map();
for(let [u,v,h,res] of p.observations){let x=div(q(BigInt(u)),scale[0]),y=div(q(BigInt(v)),scale[1]),f=[0n,1n];for(let [a,b,c] of weights)f=add(f,sp(add(sp(x,ki,a),sp(y,ki,b)),ko,c));f=mul(f,scale[2]);if(round(f)+BigInt(res)!==BigInt(h))mismatch++;if(res===0)zero++;let err=abs(sub(q(BigInt(h)),f));if(cmp(err,mx)>0)mx=err;if(cmp(err,max)>0)max=err;let val=num(err)/100;all.push(val);sum2+=val*val;thresholds.forEach((t,i)=>{if(cmp(err,q(BigInt(t)))<=0)within[i]++});n++;let key=u+","+v;if(uv.has(key)){dup++;if(uv.get(key)!==h)conflict++}else uv.set(key,h)}
pm.push(num(mx)/100)}
const quant=(a,p)=>a.slice().sort((x,y)=>x-y)[Math.ceil(a.length*p)-1];
if(n!==12713||patchIds.size!==56)throw Error("counts");
return {patches:patchIds.size,observations:n,mismatches:mismatch,roundedResidualZeros:zero,duplicateUV:dup,duplicateUVConflictingHeight:conflict,absoluteUnroundedHeightError_mm:{median:quant(all,.5),p90:quant(all,.9),p99:quant(all,.99),max:num(max)/100,rmse:Math.sqrt(sum2/n)},patchMaximumError_mm:{median:quant(pm,.5),p90:quant(pm,.9),max:Math.max(...pm)},withinFixedBands:thresholds.map((t,i)=>({mm:t/100,count:within[i]}))};
}
if(require.main===module){
 const fs=require("node:fs"),crypto=require("node:crypto");if(process.argv.length!==4)throw Error("Usage: node independent_height.js private.json report.json");
 const raw=fs.readFileSync(process.argv[2]),hash=crypto.createHash("sha256").update(raw).digest("hex");
 if(hash!=="259adc6248033f970e993c36824b6667d517a2fd2b6943837ee5b5241056697f")throw Error("private export digest");
 const r={...audit(JSON.parse(raw.toString("utf8"))),input_sha256:hash};
 fs.writeFileSync(process.argv[3],JSON.stringify(r,null,2)+"\n",{flag:"wx"});console.log(JSON.stringify(r,null,2));if(r.mismatches)process.exitCode=1;
}
module.exports={audit};
