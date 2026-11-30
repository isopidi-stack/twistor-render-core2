/* M20 higher degree lift; node higher_lifts.js */
function liftLab(){
const c=(r=0n,i=0n)=>[BigInt(r),BigInt(i)],add=(a,b)=>c(a[0]+b[0],a[1]+b[1]),mul=(a,b)=>c(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]),zero=a=>a[0]===0n&&a[1]===0n,eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],pow=(a,n)=>{let b=c(1);for(let k=0;k<n;k++)b=mul(b,a);return b};
const vec=(n)=>Array.from({length:n},(_,j)=>j), key=a=>a.join(","), index=(i)=>vec(4).map(j=>i===j?1:0), scale=(a,n)=>a.map(x=>x*n), plus=(a,b)=>a.map((x,j)=>x+b[j]);
function monomials(d){let a=[];for(let i=0;i<=d;i++)for(let j=0;j<=d-i;j++)for(let k=0;k<=d-i-j;k++)a.push([i,j,k,d-i-j-k]);return a}
const mon=(r,a)=>a.reduce((v,n,j)=>mul(v,pow(r[j],n)),c(1));
function bin(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r}
const shear=(r,i,j,t)=>r.map((x,k)=>k===i?add(x,mul(t,r[j])):x);
function liftShear(v,exps,map,i,j,t){return exps.map(a=>{let sum=c();for(let k=0;k<=a[i];k++){let b=[...a];b[i]-=k;b[j]+=k;sum=add(sum,mul(mul(c(bin(a[i],k)),pow(t,k)),v[map.get(key(b))]))}return sum})}
const same=(r,s)=>r.some(v=>!zero(v))&&s.some(v=>!zero(v))&&r.every((x,i)=>r.every((y,j)=>eq(mul(x,s[j]),mul(y,s[i]))));
const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const states=[[c(1),c(),c(),c()],[c(),c(1),c(),c()],[c(),c(),c(1),c()],[c(),c(),c(),c(1)],[c(1),c(0,1),c(-2,3),c(4,1)],[c(1),c(1),c(1),c(1)],[c(1,-2),c(0),c(5,2),c(-3)],[c(0),c(1,1),c(0),c(2,-1)]];
for(let k=1;k<=16;k++)states.push(vec(4).map(j=>c((k*(j+3)+j*j)%11-5,(k*(j+7)+3*j)%13-6)));
const out=[],scales=[];
for(let d of [2,3,4,6,8,10]){
let exps=monomials(d),map=new Map(exps.map((a,i)=>[key(a),i]));let count={projectiveRecovery:0,quadraticBinomialConstraints:0,firstShearCovariance:0,secondShearCovariance:0,inverseChain:0,gauge:0},n=exps.length;
for(let r of states){
 let v=exps.map(a=>mon(r,a));assert(v.some(x=>!zero(x)),"nonzero lift");
 for(let k=0;k<4;k++)if(!zero(r[k])){let p=vec(4).map(j=>v[map.get(key(plus(scale(index(k),d-1),index(j))))]);assert(same(r,p),"pivot");count.projectiveRecovery++}
 for(let a of exps){for(let i=0;i<4;i++)if(a[i]>0){for(let j=0;j<4;j++)if(i!==j){let b=scale(index(j),d),aa=[...a],bb=[...b];aa[i]--;aa[j]++;bb[j]--;bb[i]++;assert(eq(mul(v[map.get(key(a))],v[map.get(key(b))]),mul(v[map.get(key(aa))],v[map.get(key(bb))])),"binomial");count.quadraticBinomialConstraints++}}}
 const t=c(2,-1),u=c(-1,2),rr=shear(r,0,1,t),rrr=shear(rr,2,0,u),v1=liftShear(v,exps,map,0,1,t),v2=liftShear(v1,exps,map,2,0,u);
 for(let k=0;k<n;k++){assert(eq(v1[k],mon(rr,exps[k])),"first covariance");count.firstShearCovariance++;assert(eq(v2[k],mon(rrr,exps[k])),"second covariance");count.secondShearCovariance++}
 const undo=liftShear(liftShear(v2,exps,map,2,0,c(1,-2)),exps,map,0,1,c(-2,1));
 for(let k=0;k<n;k++){assert(eq(undo[k],v[k]),"inverse");count.inverseChain++}
 const g=c(-2,3),gr=r.map(x=>mul(g,x)),gv=exps.map(a=>mon(gr,a)),gd=pow(g,d);for(let k=0;k<n;k++){assert(eq(gv[k],mul(gd,v[k])),"homogeneous gauge");count.gauge++}
}
out.push({degree:d,ambientProjectiveDimension:n-1,coordinates:n,states:states.length,counts:count});
for(let e of [20,180,400,600,1000]){
 let base=[0,e,e+1,e+2];let v=exps.map(a=>{let E=a.reduce((t,x,j)=>t+x*base[j],0);return 2**(-E)});let missing=v.filter(x=>x===0).length;let p=vec(4).map(j=>v[map.get(key(plus(scale(index(0),d-1),index(j))))]);
 assert(p.every((x,j)=>x===2**(-base[j])),"extreme pivot");
 scales.push({degree:d,offsetExponent:e,monomials:n,underflowedNonzeroMonomials:missing,pivotRecoversAllBaseCoordinates:true})
}
for(let e of [-400,400]){
 let raw=[0,-20,-40,-60].map(x=>2**(e+x)),v=exps.map(a=>a.reduce((t,n,j)=>t*(n===0?1:raw[j]**n),1)),r=raw.map(x=>x/raw[0]),stable=exps.map(a=>a.reduce((t,n,j)=>t*(n===0?1:r[j]**n),1));
 assert(stable.every(Number.isFinite)&&stable.every(x=>x>0),"normalize");
 scales.push({degree:d,commonScaleExponent:e,monomials:n,rawNonfinite:v.filter(x=>!Number.isFinite(x)).length,rawZero:v.filter(x=>x===0).length,normalizedAllRepresentable:true})
}
}
return {exact:out,scales,qualification:"Exact Gaussian-integer arithmetic checks specific complex linear shears and their inverses. Binary64 power-of-two stress retains all base coordinates via pivot, but some mathematically nonzero higher monomials round to zero. Common scaling is distinct from small relative coordinates. No new degrees of freedom."}
}
console.log(JSON.stringify(liftLab(),null,2));
