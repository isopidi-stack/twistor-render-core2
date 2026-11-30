/* Explicitly lossy coordinate quantization study, in input coordinate units. */
function fidelity(L,input,step){
if(!(Number.isFinite(step)&&step>0))throw Error("positive step required");
let p=L.parse(input),q=p.raw.slice(),maxComponent=0,maxEuclidean=0;
for(let i=0;i<p.n;i++){let d=[];for(let j=0;j<3;j++){let k=15*i+4*j,x=L.wf(L.r(p.raw,k)),y=L.wf(L.fw(Math.round(x/step)*step));if(!Number.isFinite(y))throw Error("quantization overflow");q.set(L.u(L.fw(y)),k);d.push(Math.abs(x-y));maxComponent=Math.max(maxComponent,Math.abs(x-y))}maxEuclidean=Math.max(maxEuclidean,Math.hypot(...d))}
let output=L.cat([p.h,q]);return {output,report:{step,maximumComponentDisplacement:maxComponent,maximumEuclideanDisplacement:maxEuclidean,benchmark:L.bench(output)}}
}
const {lab}=require('./ply_argon_bench.js'),fs=require('node:fs'),L=lab();const input=process.argv[2]?new Uint8Array(fs.readFileSync(process.argv[2])):L.synthetic(50000),step=Number(process.argv[3]||0.0001),r=fidelity(L,input,step);fs.writeFileSync('quantized_only.ply',r.output,{flag:'wx'});console.log(JSON.stringify(r.report,null,2));
