/* M20 precision experiment; node precision.js */
function precisionLab(data){
const buf=new ArrayBuffer(8),dv=new DataView(buf),D=(n=0n,e=0)=>[n,e],zero=D(),one=D(1n),neg=x=>D(-x[0],x[1]);
function from(x){if(!Number.isFinite(x))throw Error("nonfinite");dv.setFloat64(0,x);let b=dv.getBigUint64(0),s=b>>63n?-1n:1n,k=Number((b>>52n)&2047n),m=b&((1n<<52n)-1n);return k?D(s*(m+(1n<<52n)),k-1075):D(s*m,-1074)}
function add(x,y){if(x[0]===0n)return y;if(y[0]===0n)return x;let e=Math.min(x[1],y[1]);return D((x[0]<<BigInt(x[1]-e))+(y[0]<<BigInt(y[1]-e)),e)}
const sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>D(x[0]*y[0],x[1]+y[1]),bits=n=>n.toString(2).length;
function roundRatio(x,y=one){if(y[0]===0n)return NaN;if(x[0]===0n)return 0;let a=x[0],b=y[0],sign=(a<0n)!==(b<0n)?-1:1;a=a<0n?-a:a;b=b<0n?-b:b;let e=x[1]-y[1],k=bits(a)-bits(b);if(k>=0?a<(b<<BigInt(k)):(a<<BigInt(-k))<b)k--;let p=Math.max(k+e-52,-1074),shift=e-p;if(shift>=0)a<<=BigInt(shift);else b<<=BigInt(-shift);let q=a/b,r=a%b;if(2n*r>b||(2n*r===b&&(q&1n)))q++;return sign*Number(q)*2**p}
const C=(a=0,b=0)=>[a,b],fa=(a,b)=>C(a[0]+b[0],a[1]+b[1]),fn=a=>C(-a[0],-a[1]),fm=(a,b)=>C(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]),fc=a=>C(a[0],-a[1]),fmag=a=>Math.hypot(...a),fmm=(A,p)=>A.map(r=>r.reduce((v,x,i)=>fa(v,fm(x,p[i])),C())),fmat=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((v,x,k)=>fa(v,fm(x,B[k][j])),C()))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),dag=A=>tr(A).map(r=>r.map(fc)),id=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>C(i===j?1:0)));
const ec=x=>x.map(from),ea=(a,b)=>[add(a[0],b[0]),add(a[1],b[1])],en=a=>a.map(neg),em=(a,b)=>[sub(mul(a[0],b[0]),mul(a[1],b[1])),add(mul(a[0],b[1]),mul(a[1],b[0]))],ej=a=>[a[0],neg(a[1])],ez=[zero,zero],ev=(A,p)=>A.map(r=>r.reduce((v,x,i)=>ea(v,em(x,p[i])),ez)),eM=A=>A.map(r=>r.map(ec)),eV=x=>x.map(ec);
const Q=[id(4).map((_,i)=>id(4)[(i+2)%4]),...Array.from({length:4},()=>Array.from({length:4},()=>Array.from({length:4},()=>C())))];
Q[1][2][2]=Q[1][3][3]=C(1);Q[2][2][3]=Q[2][3][2]=C(1);Q[3][2][3]=C(0,-1);Q[3][3][2]=C(0,1);Q[4][2][2]=C(1);Q[4][3][3]=C(-1);
function fform(r,Q){let val=0,sa=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++){let a=fm(fm(fc(r[i]),Q[i][j]),r[j])[0];val+=a;sa+=Math.abs(a)}return {val,sa}}
function eform(r,Q){let a=ez;for(let i=0;i<4;i++)for(let j=0;j<4;j++)a=ea(a,em(em(ej(r[i]),Q[i][j]),r[j]));return a[0]}
function fdir(p){let [a,b]=p.slice(2),v=fm(fc(a),b),n=fmag(a)**2+fmag(b)**2;return [2*v[0]/n,2*v[1]/n,(fmag(a)**2-fmag(b)**2)/n]}
function edir(z){let [a,b]=z.slice(2),v=em(ej(a),b),aa=em(ej(a),a)[0],bb=em(ej(b),b)[0],n=add(aa,bb);return [roundRatio(mul(D(2n),v[0]),n),roundRatio(mul(D(2n),v[1]),n),roundRatio(sub(aa,bb),n)]}
function fDense(r,qr){let n=fform(r,qr[1]);return {d:qr.slice(2).map(q=>fform(r,q).val/n.val),norm:n.val,cancel:n.sa/Math.abs(n.val)}}
const err=(a,b)=>a.every(Number.isFinite)?Math.max(...a.map((x,i)=>Math.abs(x-b[i]))):null;
function maximum(a){return Math.max(...a.filter(Number.isFinite))}
const actual=[...data.geometry.scene.map(s=>s.Z),...data.histories.map(s=>s.Z)];let results=[];
for(let j=0;j<data.geometry.frames.length;j++){let F=data.geometry.frames[j],B=eM(F.B),qr=F.QR.map(eM),den=[0,0,0,0],dense=[],fact=[],exactDense=[],exactFact=[],direct=[],can=[],rankRisk=0;
for(let z of actual){let ref=edir(eV(z)),r=fmm(F.C,z.map(fc)),er=eV(r),f=fDense(r,F.QR),rec=fmm(F.B,r).map(fc),erec=ev(B,er).map(ej),n=eform(er,qr[1]);dense.push(err(f.d,ref));fact.push(err(fdir(rec),ref));exactDense.push(err(qr.slice(2).map(q=>roundRatio(eform(er,q),n)),ref));exactFact.push(err(edir(erec),ref));direct.push(err(fdir(z),ref));can.push(f.cancel)}
results.push({frame:j,samples:actual.length,dense:maximum(dense),factorized:maximum(fact),exactAccumulationRoundedDense:maximum(exactDense),exactAccumulationRoundedFactors:maximum(exactFact),direct:maximum(direct),maxNormCancellation:maximum(can),denseErrors:dense,factorizedErrors:fact,exactDenseErrors:exactDense,exactFactorErrors:exactFact,cancellationScores:can})}
let selection={worstDense:0,worstFactor:0,worstExactFactor:0,counts:[0,0,0],oracleBestFactor:0};
for(let i=0;i<actual.length;i++){let j=results.reduce((best,f,k)=>f.cancellationScores[i]<results[best].cancellationScores[i]?k:best,0);selection.counts[j]++;selection.worstDense=Math.max(selection.worstDense,results[j].denseErrors[i]);selection.worstFactor=Math.max(selection.worstFactor,results[j].factorizedErrors[i]);selection.worstExactFactor=Math.max(selection.worstExactFactor,results[j].exactFactorErrors[i]);selection.oracleBestFactor=Math.max(selection.oracleBestFactor,Math.min(...results.map(f=>f.factorizedErrors[i])))}
let stress=[];const z=[C(1,0),C(0,1),C(.375,.125),C(-.25,.5)],ref=edir(eV(z)); // synthetic general CP3 state, not assumed null
for(let k of [0,10,20,26,30,40,50,53,54,60,100,500,1000]){
let t=2**k,A=id(4),B=id(4);A[2][0]=A[3][1]=C(t);B[2][0]=B[3][1]=C(-t);
let r=fmm(A,z.map(fc)),qr=Q.map(q=>fmat(fmat(dag(B),tr(q)),B)),f=fDense(r,qr),rec=fmm(B,r).map(fc),exactR=ev(eM(A),eV(z.map(fc))),exactRec=ev(eM(B),exactR).map(ej),roundedRec=ev(eM(B),eV(r)).map(ej),normExact=eform(exactRec,eM(Q[1])),keep=edir(exactRec),rounded=edir(roundedRec);
let lost=exactRec.some((a,i)=>a.some((b,j)=>sub(b,eV(z)[i][j])[0]!==0n));
stress.push({k,denseError:err(f.d,ref),denseNorm:Number.isFinite(f.norm)?f.norm:null,denseCancellation:Number.isFinite(f.cancel)?f.cancel:null,factorizedError:err(fdir(rec),ref),exactRoundedCoordinatesError:err(rounded,ref),retainedExactFactorsError:err(keep,ref),exactCoordinateRecovery:!lost,exactNorm:roundRatio(normExact)})}
let rounding={roundTrip:0,ties:0,ratios:0};for(let x of [0,1,-1,Math.PI,Number.MIN_VALUE,2**-1022,Number.MAX_VALUE,2**1000,2**-1000]){if(roundRatio(from(x))!==x)throw Error("roundtrip");rounding.roundTrip++}
for(let [x,y] of [[D((1n<<53n)+1n,-53),1],[D((1n<<53n)+3n,-53),1+2**-51],[D(1n,-1075),0],[D(3n,-1075),2*Number.MIN_VALUE]]){if(roundRatio(x)!==y)throw Error("tie");rounding.ties++}
for(let a=1;a<=32;a++)for(let b=1;b<=32;b++){if(roundRatio(D(BigInt(a)),D(BigInt(b)))!==a/b)throw Error("ratio");rounding.ratios++}
return {actualStates:actual.length,actualFrames:results.map(({denseErrors,factorizedErrors,exactDenseErrors,exactFactorErrors,cancellationScores,...r})=>r),selection,stress,rounding,referenceDirection:ref,qualification:"Exact dyadic arithmetic and correctly rounded ratios for finite represented inputs; reference uses represented Z, not exact physical inputs. Dense Q and C/B in M19 are already rounded. Synthetic shear is a coordinate stress test, not a physical Lorentz transform. Selection uses norm contraction cancellation proxy only."}
}
const fs=require('node:fs'),path=require('node:path'); const data=JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/results.json'),'utf8')); console.log(JSON.stringify(precisionLab(data),null,2));
