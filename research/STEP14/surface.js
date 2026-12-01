"use strict";
function createSurface(a){
"use strict";
const q=a.Q,Z=q(0n),O=q(1n),add=a.qa,sub=a.qs,mul=a.qm,div=a.qd,cmp=a.qc,eq=a.qe;
const req=(b,m)=>{if(!b)throw Error(m)};
const rat=x=>{req(Array.isArray(x)&&x.length===2&&typeof x[0]==="bigint"&&typeof x[1]==="bigint"&&x[1]>0n,"rational required");return q(x[0],x[1])};
const vec=x=>{req(Array.isArray(x)&&x.length===3,"3-vector");return x.map(rat)};
const at=(o,d,s)=>add(o,mul(d,s)),dot=(x,y)=>x.reduce((v,n,i)=>add(v,mul(n,y[i])),Z);
const sorted=x=>x.slice().sort(cmp).filter((v,i,b)=>i===0||!eq(v,b[i-1]));
function spline(s){req(s&&Array.isArray(s.knots)&&Array.isArray(s.weights)&&s.knots.length===s.weights.length&&s.knots.length>=2&&s.knots.length<=64,"spline shape");let k=s.knots.map(rat),w=s.weights.map(rat);req(k.every((v,i)=>i===0||cmp(v,k[i-1])>0),"knot order");return {knots:k,weights:w}}
function model(m){req(m&&Array.isArray(m.nodes)&&m.nodes.length<=16,"model shape");return {base:vec(m.base),nodes:m.nodes.map(n=>({u:spline(n.u),v:spline(n.v),outer:spline(n.outer)}))}}
function sp(s,x){let k=s.knots,w=s.weights;if(cmp(x,k[0])<=0)return w[0];if(cmp(x,k.at(-1))>=0)return w.at(-1);let i=1;while(cmp(x,k[i])>0)i++;return add(w[i-1],mul(div(sub(x,k[i-1]),sub(k[i],k[i-1])),sub(w[i],w[i-1])))}
function evaluate(m,u,v){return m.nodes.reduce((s,n)=>add(s,sp(n.outer,add(sp(n.u,u),sp(n.v,v)))),add(m.base[0],add(mul(m.base[1],u),mul(m.base[2],v))))}
function clip(l,h,o,d,lo,hi){if(cmp(d,Z)===0)return cmp(o,lo)>=0&&cmp(o,hi)<=0?[l,h]:null;let p=div(sub(lo,o),d),r=div(sub(hi,o),d);if(cmp(p,r)>0)[p,r]=[r,p];l=cmp(l,p)>0?l:p;h=cmp(h,r)<0?h:r;return cmp(l,h)<=0?[l,h]:null}
function solve(input){
 const m=model(input.model),o=vec(input.origin),d=vec(input.direction);
 req(d.some(x=>cmp(x,Z)!==0),"zero ray");let [l,h]=input.domain.map(rat);
 req(cmp(l,Z)>=0&&cmp(l,h)<=0,"finite forward domain");
 req(Array.isArray(input.uvBox)&&input.uvBox.length===2,"uv box");
 for(let i=0;i<2;i++){let [lo,hi]=input.uvBox[i].map(rat);req(cmp(lo,hi)<=0,"uv range");let v=clip(l,h,o[i],d[i],lo,hi);if(!v)return {domain:null,breakpoints:[],roots:[],coincident:[]};[l,h]=v}
 const p=s=>o.map((x,i)=>at(x,d[i],s));
 const f=s=>{let [u,v,w]=p(s);return sub(w,evaluate(m,u,v))};
 let cuts=[l,h];
 for(let n of m.nodes)for(let i=0;i<2;i++)if(cmp(d[i],Z)!==0)for(let k of (i?n.v:n.u).knots){
    let x=div(sub(k,o[i]),d[i]);if(cmp(x,l)>0&&cmp(x,h)<0)cuts.push(x)
 }
 const inner=sorted(cuts);
 for(let j=0;j+1<inner.length;j++){
   let x=inner[j],y=inner[j+1],px=p(x),py=p(y);
   for(let n of m.nodes){
     let g0=add(sp(n.u,px[0]),sp(n.v,px[1])),g1=add(sp(n.u,py[0]),sp(n.v,py[1]));
     if(eq(g0,g1))continue;
     for(let k of n.outer.knots){let t=div(sub(k,g0),sub(g1,g0));if(cmp(t,Z)>0&&cmp(t,O)<0)cuts.push(add(x,mul(t,sub(y,x))))}
   }
 }
 cuts=sorted(cuts);let roots=[],coincident=[];
 const values=cuts.map(f);
 for(let i=0;i<cuts.length;i++)if(eq(values[i],Z))roots.push(cuts[i]);
 for(let i=0;i+1<cuts.length;i++){
   let x=cuts[i],y=cuts[i+1],fx=values[i],fy=values[i+1];
   if(eq(fx,Z)&&eq(fy,Z)){if(coincident.length&&eq(coincident.at(-1)[1],x))coincident.at(-1)[1]=y;else coincident.push([x,y]);continue}
   if(cmp(fx,Z)*cmp(fy,Z)<0)roots.push(add(x,mul(div(sub(Z,fx),sub(fy,fx)),sub(y,x))))
 }
 roots=sorted(roots).filter(x=>!coincident.some(([l,h])=>cmp(l,x)<=0&&cmp(x,h)<=0));
 return {domain:[l,h],breakpoints:cuts,roots,coincident};
}
function worldQuery({anchor,quaternion,event,spinor,model,domain,uvBox}){
 const {R}=a.quaternion(quaternion.map(rat)),Rt=a.tr(R),A=vec(anchor);
 const e=a.recoverEvent(a.plane(event)),d=a.direction(spinor),Zray=a.ray(event,spinor);
 const localOrigin=Rt.map(r=>dot(r,e.xyz.map((x,i)=>sub(x,A[i])))),localDir=Rt.map(r=>dot(r,d));
 const intersections=solve({model,origin:localOrigin,direction:localDir,domain,uvBox});
 const hits=intersections.roots.map(s=>{let xyz=e.xyz.map((x,i)=>at(x,d[i],s)),time=add(e.t,s),X=a.event(xyz,time);req(a.same(a.ray(X,spinor),Zray),"incidence");return {s,xyz,time,event:X}});
 return {intersections,hits,ray:Zray,localOrigin,localDirection:localDir};
}
return {model,evaluate,solve,worldQuery};
}
module.exports={createSurface};
