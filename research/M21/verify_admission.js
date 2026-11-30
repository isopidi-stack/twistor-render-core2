/* M21 independent exact admission witness replay. */
function admissionCheck(s){
const P=BigInt(s.gridBits),v=new DataView(new ArrayBuffer(8));
function dyad(x){v.setFloat64(0,x);let b=v.getBigUint64(0),k=Number((b>>52n)&2047n),n=(b&((1n<<52n)-1n))+(k?1n<<52n:0n);if(k===2047)throw Error("nonfinite");if(b>>63n)n=-n;return [n,BigInt(k?k-1075:-1074)]}
function cmp(candidate,endpoint,epsilon){let [x,xe]=dyad(candidate),[e,ee]=dyad(epsilon),q=[xe,ee,-P].reduce((a,b)=>a<b?a:b);let a=(x<<(xe-q))-(BigInt(endpoint)<<(-P-q));if(a<0n)a=-a;return a<=(e<<(ee-q))}
const accepted=(r,j,e)=>r.rawPhysical[j].every(x=>cmp(r.roundedPhysicalMidpoint[j],x,e));
let checked=0;for(let r of s.reports)for(let a of r.admission)for(let j=0;j<4;j++){if(accepted(r,j,a.epsilon)!==a.components[j])throw Error("admission mismatch");checked++}
let counts=[];for(let N of [64,256,1024])for(let e of [1e-4,1e-6,2e-7,1e-7,1e-8,1e-10,1e-15,1e-17]){let rows=s.reports.filter(r=>r.N===N);counts.push({N,epsilon:e,fullRaysAccepted:rows.filter(r=>[0,1,2,3].every(j=>accepted(r,j,e))).length,transmittancesAccepted:rows.filter(r=>accepted(r,0,e)).length})}
return {checked,counts,qualification:"Exact cross-multiplication of original represented binary64 candidate and tolerance with archived integer endpoints. Additional tolerances use same archived candidates, not new physical evaluations."}}
console.log(JSON.stringify(admissionCheck(require('./results.json')),null,2));
