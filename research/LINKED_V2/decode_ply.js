/* Independent decoder of persisted PLY link payload. */
function decodePLY(saved){
const r=saved.arbitrary,D=BigInt(r.denominator),n=r.points,edges=r.links.map(([a,b,d])=>[a,b,d.map(BigInt)]),p=new Array(n),queue=[0],adj=Array.from({length:n},()=>[]);p[0]=r.anchor.map(BigInt);
for(let [a,b,d] of edges){adj[a].push([b,d]);adj[b].push([a,d.map(x=>-x)])}
let consistency=0;
for(let i=0;i<queue.length;i++){let a=queue[i];for(let [b,d] of adj[a]){let v=p[a].map((x,j)=>x+d[j]);if(p[b]){if(v.some((x,j)=>x!==p[b][j]))throw Error("cycle conflict");consistency++}else{p[b]=v;queue.push(b)}}}
if(queue.length!==n)throw Error("unresolved vertices");
const out="ply\nformat ascii 1.0\nelement vertex "+n+"\nproperty double x\nproperty double y\nproperty double z\nproperty uchar red\nproperty uchar green\nproperty uchar blue\nend_header\n"+p.map(v=>[...v.slice(1,4).map(x=>Number(x)/Number(D)),...v.slice(4).map(Number)].join(" ")).join("\n")+"\n";
return {ply:out,vertices:n,consistency}
}
if(require.main===module)process.stdout.write(decodePLY(require('./results.json')).ply);module.exports={decodePLY};
