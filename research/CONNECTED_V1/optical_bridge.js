/* Connect exact geometric timeline to existing M21 bounded optical evaluator. */
function opticalBridge(core,scene,prior,source){
const start=source.indexOf("function m21"),end=source.lastIndexOf("const fs=require");if(start<0||end<start)throw Error("M21 source contract");
let body=source.slice(start,end);
function replaceOnce(a,b){if(body.split(a).length!==2)throw Error("unexpected M21 adapter source "+a);body=body.replace(a,b)}
replaceOnce("let p=prior.evidence.find(x=>x.camera===H.camera).odeReference;","");replaceOnce("rk4Reference:p,rk4InsidePhysical:state.map((v,i)=>encloses(v,p[i])),","");replaceOnce("for(let N of [64,256,1024])","for(let N of [64,256])");
const fn=new Function(body+"\nreturn m21;")(),data={...scene,histories:core.selected.map(h=>({camera:h.camera,pixel:h.pixel,origin:h.origin,direction:h.direction}))};
const r=fn(data,prior),reports=r.reports.map(x=>({...x,tick:core.selected.find(h=>h.camera===x.camera).tick}));
const checks={histories:0,componentDepths:0,refinementIntersections:0};for(let ev of r.evidence){checks.histories++;for(let cell of ev.cells)for(let a of cell.depths){if(BigInt(a[0])<0n||BigInt(a[1])<BigInt(a[0]))throw Error("depth");checks.componentDepths++}}
for(let h of core.selected){let rows=reports.filter(r=>r.camera===h.camera);for(let j=0;j<4;j++){let a=rows[0].rawPhysical[j].map(BigInt),b=rows[1].rawPhysical[j].map(BigInt);if(a[0]>b[1]||b[0]>a[1])throw Error("disjoint refinements");checks.refinementIntersections++}}
return {reports,evidence:r.evidence,checks,gridBits:r.gridBits,adapterChanges:["select 64 and 256 intervals","remove historical RK4 comparison because trajectory differs"],qualification:"M21 continuous transfer bounds on the exact represented binary64 origin and direction supplied at this interface, finite [0,10], static M19 Gaussian geometry and two source color groups. Exact CP3 direction differs from the rounded optical input by the separately retained rational error witness. This increment does NOT propagate that interface error into the optical bound; no combined exact-twistor-to-radiance guarantee. Each frame is a frozen-scene observation, not a retarded moving-media calculation."}
}
const fs=require('node:fs'),path=require('node:path');console.log(JSON.stringify(opticalBridge(require('./results.json'),require('../M19/results.json'),require('../M19/history_results.json'),fs.readFileSync(path.join(__dirname,'../M21/experiment.js'),'utf8'))));
