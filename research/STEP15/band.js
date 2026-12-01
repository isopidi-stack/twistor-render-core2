"use strict";
function createBand(a,S){
 const q=a.Q,z=q(0n),one=q(1n),add=a.qa,sub=a.qs,mul=a.qm,div=a.qd,cmp=a.qc,eq=a.qe;
 const rat=x=>{if(!Array.isArray(x)||x.length!==2||typeof x[0]!=="bigint"||typeof x[1]!=="bigint"||x[1]<=0n)throw Error("rational");return q(x[0],x[1])};
 const min=(x,y)=>cmp(x,y)<=0?x:y,max=(x,y)=>cmp(x,y)>=0?x:y;
 function residual(input){
  const m=S.model(input.model),o=input.origin.map(rat),d=input.direction.map(rat);
  return t=>{let [u,v,h]=o.map((x,i)=>add(x,mul(d[i],t)));return sub(h,S.evaluate(m,u,v))};
 }
 function merge(intervals){
  let out=[];for(let [l,h] of intervals.slice().sort((x,y)=>cmp(x[0],y[0])||cmp(x[1],y[1]))){let last=out.at(-1);if(last&&cmp(l,last[1])<=0)last[1]=max(last[1],h);else out.push([l,h])}return out;
 }
 function solve(input,lower,upper){
  lower=rat(lower);upper=rat(upper);if(cmp(lower,upper)>0)throw Error("inverted band");
  const B=S.solve(input);if(!B.domain)return {domain:null,intervals:[]};
  const f=residual(input),cuts=B.breakpoints,intervals=[];
  if(cuts.length===1){let g=f(cuts[0]);if(cmp(g,lower)>=0&&cmp(g,upper)<=0)intervals.push([cuts[0],cuts[0]])}
  for(let i=0;i+1<cuts.length;i++){
   const l=cuts[i],h=cuts[i+1],g=f(l),k=f(h),delta=sub(k,g);
   if(eq(delta,z)){if(cmp(g,lower)>=0&&cmp(g,upper)<=0)intervals.push([l,h]);continue}
   let p=div(sub(lower,g),delta),r=div(sub(upper,g),delta);if(cmp(p,r)>0)[p,r]=[r,p];
   p=max(z,p);r=min(one,r);if(cmp(p,r)<=0)intervals.push([add(l,mul(sub(h,l),p)),add(l,mul(sub(h,l),r))]);
  }
  return {domain:B.domain,intervals:merge(intervals)};
 }
 // Alternative construction via intersections with both offset surfaces, not affine clipping.
 function boundaryReference(input,lower,upper){
  lower=rat(lower);upper=rat(upper);if(cmp(lower,upper)>0)throw Error("inverted band");
  let M=S.model(input.model);
  const shifted=k=>({...input,model:{...M,base:[add(M.base[0],k),M.base[1],M.base[2]]}});
  let L=S.solve(shifted(lower)),U=S.solve(shifted(upper));
  if(!L.domain)return {domain:null,intervals:[]};
  const cuts=[...L.domain,...L.roots,...U.roots,...L.coincident.flat(),...U.coincident.flat()].sort(cmp).filter((x,i,arr)=>i===0||!eq(x,arr[i-1]));
  const f=residual(input),inside=x=>{let y=f(x);return cmp(y,lower)>=0&&cmp(y,upper)<=0},out=[];
  for(let i=0;i<cuts.length;i++){let x=cuts[i];if(inside(x))out.push([x,x]);if(i+1<cuts.length&&inside(div(add(x,cuts[i+1]),q(2n))))out.push([x,cuts[i+1]])}
  return {domain:L.domain,intervals:merge(out)};
 }
 return {solve,boundaryReference,contains:(out,t)=>out.intervals.some(([l,h])=>cmp(l,t)<=0&&cmp(t,h)<=0)};
}
module.exports={createBand};
