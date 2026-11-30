/* Independent serialized recipe decoder and multiscale residual verifier. */
function decoderLab(saved,reference){
const B=BigInt,add=(a,b)=>a.map((x,i)=>x+b[i]),neg=a=>a.map(x=>-x),eq=(a,b)=>a.every((x,i)=>x===b[i]),check=(v,m)=>{if(!v)throw Error(m)},r=saved.recipe,[nx,ny,nt]=r.grid,s=r.spatialCoefficients,t=r.temporalCoefficients,cc=r.colorCoefficients.map(row=>row.map(B)),D=B(r.denominator),root=r.anchor.map(B),start=r.timeStart;
function edgeI(i,j,k){return [0n,B(s.xStep),B(t.vYI)*B(k),B(s.zI)*(2n*B(i)+1n)+B(s.zIJ)*B(j)+B(t.vZI)*B(k),...cc.map(row=>row[0])]}
function edgeJ(i,j,k){return [0n,B(t.vXJ)*B(k),B(s.yStep),B(s.zJ)+B(s.zIJ)*B(i)+B(t.vZJ)*B(k),...cc.map(row=>row[1])]}
function edgeK(i,j){return [B(t.timeStep),B(t.vX0)+B(t.vXJ)*B(j),B(t.vYI)*B(i),B(t.vZ0)+B(t.vZI)*B(i)+B(t.vZJ)*B(j),...cc.map(row=>row[2])]}
function move(p,from,to,order){let a=[...from],v=[...p];for(let d of order){while(a[d]!==to[d]){let sign=to[d]>a[d]?1:-1;if(sign<0)a[d]--;let e=d===0?edgeI(...a):d===1?edgeJ(...a):edgeK(...a);v=add(v,sign>0?e:neg(e));if(sign>0)a[d]++}}return v}
const key=(i,j,k)=>(k-start)*nx*ny+j*nx+i;
let counts={directRandomAccess:0,alternatePath:0,observerAnchorRecovery:0,multiscaleResidualRecovery:0},states=[];
for(let k=start;k<start+nt;k++)for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
let q=move(root,[0,0,0],[i,j,k],[2,0,1]),v=reference[key(i,j,k)];check(eq(q,v),"serialized decode");counts.directRandomAccess++;let p=move(root,[0,0,0],[i,j,k],[1,0,2]);check(eq(p,q),"alternate path");counts.alternatePath++;states.push(q)}
for(let a of [[0,0,start],[3,5,-2],[7,7,12],[2,1,0]]){let anchor=states[key(...a)];for(let k=start;k<start+nt;k++)for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){check(eq(move(anchor,a,[i,j,k],[0,2,1]),states[key(i,j,k)]),"observer start");counts.observerAnchorRecovery++}}
// Reversible multiscale prediction on each time slice and row. Interpolate endpoints,
// store the integer numerator residual, then decode from endpoints+residual.
let residualStats={vectors:0,nonzero:0,nonzeroComponents:[0,0,0,0,0,0,0],maxAbsNumerator:"0"},max=0n;
for(let k=start;k<start+nt;k++)for(let j=0;j<ny;j++){
 const truth=i=>states[key(i,j,k)],known=new Map([[0,truth(0)],[nx-1,truth(nx-1)]]),res=[];
 function encode(l,h){if(h-l<2)return;let m=Math.floor((l+h)/2),d=B(h-l),a=B(h-m),b=B(m-l),p=truth(m).map((x,i)=>d*x-a*truth(l)[i]-b*truth(h)[i]);res.push({l,h,m,p});residualStats.vectors++;if(p.some(x=>x!==0n))residualStats.nonzero++;for(let i=0;i<p.length;i++){if(p[i]!==0n)residualStats.nonzeroComponents[i]++;let x=p[i]<0n?-p[i]:p[i];if(x>max)max=x}encode(l,m);encode(m,h)}
 encode(0,nx-1);
 for(let {l,h,m,p} of res){let d=B(h-l),a=B(h-m),b=B(m-l),x=known.get(l),y=known.get(h);check(x&&y,"hierarchy parent");let v=p.map((e,i)=>{let n=a*x[i]+b*y[i]+e;check(n%d===0n,"exact residual");return n/d});known.set(m,v);check(eq(v,truth(m)),"hierarchical recovery");counts.multiscaleResidualRecovery++}
}
residualStats.maxAbsNumerator=String(max);
return {counts,residualStats,qualification:"Reads serialized recipe coefficients rather than hardcoded source formulas. Direct graph traversal from any supplied known anchor, with additive inverse edges; not optical time reversal. Recursive 1D midpoint interpolation per row uses exact residuals; no KAN training or fractal surface theorem."}
}
const fs=require('node:fs'),path=require('node:path');const src=fs.readFileSync(path.join(__dirname,'graph.js'),'utf8'),body=src.slice(src.indexOf('function graphLab'),src.lastIndexOf('const fs=require')).replace('return {summary:{sourcePointCount','return {explicit,summary:{sourcePointCount');const ref=new Function(body+'\nreturn graphLab')()(require('../M19/results.json'));console.log(JSON.stringify(decoderLab(require('./results.json'),ref.explicit),null,2));
