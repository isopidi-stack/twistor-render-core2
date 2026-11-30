/* M19 lifted observer check: node lift.js */
function liftedLab(data){
const c=(r=0,i=0)=>[r,i],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cj=a=>[a[0],-a[1]],abs=a=>Math.hypot(...a),sub=(a,b)=>add(a,[-b[0],-b[1]]),mv=(A,r)=>A.map(row=>row.reduce((v,x,i)=>add(v,mul(x,r[i])),c())),norm=r=>Math.hypot(...r.flat());
const pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);const idx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
function wedge(p,q){let e=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e+=abs(sub(mul(p[i],q[j]),mul(p[j],q[i])))**2;return Math.sqrt(e)/(norm(p)*norm(q))}
function form(r,Q){let a=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)a+=mul(mul(cj(r[i]),Q[i][j]),r[j])[0];return a}
function lifted(v,Q){let a=0;for(let i=0;i<4;i++)for(let k=0;k<4;k++)for(let j=0;j<4;j++)a+=mul(mul(cj(v[idx(i,j)]),Q[i][k]),v[idx(k,j)])[0];return a}
let rays=[...data.geometry.scene.map(s=>({z:s.Z,d:s.a})),...data.histories.map(s=>({z:s.Z,d:s.direction}))],maxRecovery=0,maxDirection=0,maxLiftVsRelational=0,maxNull=0,count=0;
for(let ray of rays)for(let F of data.geometry.frames){let r=mv(F.C,ray.z.map(cj)),v=pairs.map(([i,j])=>mul(r[i],r[j]));let k=r.reduce((best,x,i)=>abs(x)>abs(r[best])?i:best,0),recover=Array.from({length:4},(_,i)=>v[idx(k,i)]);maxRecovery=Math.max(maxRecovery,wedge(r,recover));let n=lifted(v,F.QR[1]),d=F.QR.slice(2).map(q=>lifted(v,q)/n),den=form(r,F.QR[1]);for(let j=0;j<3;j++){maxDirection=Math.max(maxDirection,Math.abs(d[j]-ray.d[j]));maxLiftVsRelational=Math.max(maxLiftVsRelational,Math.abs(d[j]-form(r,F.QR[j+2])/den))}maxNull=Math.max(maxNull,Math.abs(lifted(v,F.QR[0]))/(norm(r)**2*norm(ray.z)**2));count++}
return {states:rays.length,frames:data.geometry.frames.length,count,maxRecovery,maxDirection,maxLiftVsRelational,maxNull,qualification:"Ten symmetric complex coordinates; lifted quadratic contractions sum over full symmetric tensor index pairs; no recovery needed for evaluating the direction ratio. Sampled scene axes and three brightest camera rays, not all pixels."}
}
const fs=require('node:fs'),p=require('node:path'); console.log(JSON.stringify(liftedLab(JSON.parse(fs.readFileSync(p.join(__dirname,'results.json'),'utf8'))),null,2));
