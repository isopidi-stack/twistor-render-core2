/* M20 exact observable acceptance; node acceptance.js */
function acceptanceLab(data){
const dv=new DataView(new ArrayBuffer(8)),D=(n=0n,e=0)=>[n,e],zero=D(),one=D(1n);
function from(x){if(!Number.isFinite(x))throw Error("nonfinite");dv.setFloat64(0,x);const b=dv.getBigUint64(0),s=b>>63n?-1n:1n,k=Number((b>>52n)&2047n),m=b&((1n<<52n)-1n);return k?D(s*(m+(1n<<52n)),k-1075):D(s*m,-1074)}
const neg=x=>D(-x[0],x[1]),abs=x=>x[0]<0n?neg(x):x;
function add(x,y){let e=Math.min(x[1],y[1]);return D((x[0]<<BigInt(x[1]-e))+(y[0]<<BigInt(y[1]-e)),e)}
const sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>D(x[0]*y[0],x[1]+y[1]),le=(x,y)=>sub(x,y)[0]<=0n,bits=n=>n.toString(2).length;
function nearest(x,y){if(y[0]<=0n)throw Error("denominator");if(x[0]===0n)return 0;let a=x[0],b=y[0],sign=a<0n?-1:1;a=a<0n?-a:a;let e=x[1]-y[1],k=bits(a)-bits(b);if(k>=0?a<(b<<BigInt(k)):(a<<BigInt(-k))<b)k--;let p=Math.max(k+e-52,-1074),s=e-p;if(s>=0)a<<=BigInt(s);else b<<=BigInt(-s);let q=a/b,r=a%b;if(2n*r>b||(2n*r===b&&(q&1n)))q++;return sign*Number(q)*2**p}
const c=(a=0,b=0)=>[a,b],ca=(a,b)=>c(a[0]+b[0],a[1]+b[1]),cm=(a,b)=>c(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]),cj=a=>c(a[0],-a[1]),mv=(A,v)=>A.map(r=>r.reduce((t,x,i)=>ca(t,cm(x,v[i])),c()));
function form(r,Q){let x=0,s=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++){let v=cm(cm(cj(r[i]),Q[i][j]),r[j])[0];x+=v;s+=Math.abs(v)}return {x,s}}
function direct(z){let [a,b]=z.slice(2),v=cm(cj(a),b),aa=Math.hypot(...a)**2,bb=Math.hypot(...b)**2,n=aa+bb;return [2*v[0]/n,2*v[1]/n,(aa-bb)/n]}
function target(z){let [[a,b],[c,d]]=z.slice(2).map(x=>x.map(from)),aa=add(mul(a,a),mul(b,b)),bb=add(mul(c,c),mul(d,d)),den=add(aa,bb);return {den,num:[mul(D(2n),add(mul(a,c),mul(b,d))),mul(D(2n),sub(mul(a,d),mul(b,c))),sub(aa,bb)]}}
function meets(t,v,tol){return t.den[0]>0n&&v.length===3&&v.every((x,i)=>Number.isFinite(x)&&le(abs(sub(mul(from(x),t.den),t.num[i])),mul(tol,t.den)))}
const states=[...data.geometry.scene.map(s=>s.Z),...data.histories.map(s=>s.Z)];
let rows=states.map(z=>{let t=target(z);let frames=data.geometry.frames.map(F=>{let r=mv(F.C,z.map(cj)),n=form(r,F.QR[1]);return {dense:F.QR.slice(2).map(q=>form(r,q).x/n.x),factor:direct(mv(F.B,r).map(cj)),score:n.s/Math.abs(n.x)}});let best=frames.reduce((b,f,i)=>f.score<frames[b].score?i:b,0);return {t,frames,best,direct:direct(z),nearest:t.num.map(x=>nearest(x,t.den))}});
const output=[];
for(let epsilon of [1e-12,1e-14,1e-15,2e-16,1e-16,5e-17,1e-17,0]){let tol=from(epsilon),r={epsilon,allDenseFrameCasesAccepted:0,allFactorFrameCasesAccepted:0,selectedDenseAccepted:0,selectedFactorAccepted:0,anyFactorAccepted:0,originalDirectAccepted:0,nearestBinary64Accepted:0,nearestBinary64Insufficient:0};for(let x of rows){for(let f of x.frames){r.allDenseFrameCasesAccepted+=Number(meets(x.t,f.dense,tol));r.allFactorFrameCasesAccepted+=Number(meets(x.t,f.factor,tol))}r.selectedDenseAccepted+=Number(meets(x.t,x.frames[x.best].dense,tol));r.selectedFactorAccepted+=Number(meets(x.t,x.frames[x.best].factor,tol));r.anyFactorAccepted+=Number(x.frames.some(f=>meets(x.t,f.factor,tol)));r.originalDirectAccepted+=Number(meets(x.t,x.direct,tol));let yes=meets(x.t,x.nearest,tol);r.nearestBinary64Accepted+=Number(yes);r.nearestBinary64Insufficient+=Number(!yes);if(!yes&&[x.direct,...x.frames.flatMap(f=>[f.dense,f.factor])].some(v=>meets(x.t,v,tol)))throw Error("nearest contradiction")}
output.push(r)}
// Explicit, independent witness: direction of the real spinor (1,2) is (4/5,0,-3/5).
const witness=target([[0,0],[0,0],[1,0],[2,0]]);
if(!meets(witness,[.8,0,-.6],from(1e-16))||meets(witness,[.8,0,-.6],from(1e-17)))throw Error("rational witness");
return {states:states.length,frames:data.geometry.frames.length,frameCases:states.length*data.geometry.frames.length,output,witness:"(4/5,0,-3/5) passes tolerance 1e-16 but its closest binary64 vector fails 1e-17.",qualification:"Exact cross multiplication against the represented original spinor's rational direction. Componentwise absolute error; tolerance itself is represented binary64. No bounds on physical input or transcendentals. Nearest binary64 checked using integer quotient rounding, as in precision.js. Selected frame uses a heuristic norm cancellation score, never an acceptance proof."}
}
const fs=require('node:fs'),path=require('node:path'); console.log(JSON.stringify(acceptanceLab(JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/results.json'),'utf8'))),null,2));
