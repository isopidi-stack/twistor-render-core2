/* M20 exact reference frames and conformal chains; node exact_frames.js */
function exactFrameLab(data){
const D=(n=0n,e=0)=>{if(n===0n)return [0n,0];while((n&1n)===0n){n>>=1n;e++}return[n,e]},zero=D(),one=D(1n);
const buf=new DataView(new ArrayBuffer(8));
function from(x){if(!Number.isFinite(x))throw Error("nonfinite");buf.setFloat64(0,x);let b=buf.getBigUint64(0),s=b>>63n?-1n:1n,e=Number((b>>52n)&2047n),m=b&((1n<<52n)-1n);return e?D(s*(m+(1n<<52n)),e-1075):D(s*m,-1074)}
const neg=x=>D(-x[0],x[1]),add=(x,y)=>{let e=Math.min(x[1],y[1]);return D((x[0]<<BigInt(x[1]-e))+(y[0]<<BigInt(y[1]-e)),e)},sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>D(x[0]*y[0],x[1]+y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
const c=(a=0,b=0)=>[from(a),from(b)],ca=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],cn=x=>x.map(neg),cj=x=>[x[0],neg(x[1])],cm=(x,y)=>[sub(mul(x[0],y[0]),mul(x[1],y[1])),add(mul(x[0],y[1]),mul(x[1],y[0]))],ce=(x,y)=>eq(x[0],y[0])&&eq(x[1],y[1]),cz=x=>x.every(v=>v[0]===0n);
const idx=n=>Array.from({length:n},(_,i)=>i),I=n=>idx(n).map(i=>idx(n).map(j=>c(i===j?1:0))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),dag=A=>tr(A).map(r=>r.map(cj)),mv=(A,v)=>A.map(r=>r.reduce((a,x,i)=>ca(a,cm(x,v[i])),c())),mm=(A,B)=>tr(tr(B).map(v=>mv(A,v))),me=(A,B)=>A.every((r,i)=>r.every((x,j)=>ce(x,B[i][j]))),ve=(a,b)=>a.every((x,i)=>ce(x,b[i])),same=(a,b)=>a.some(x=>!cz(x))&&b.some(x=>!cz(x))&&a.every((x,i)=>a.every((y,j)=>ce(cm(x,b[j]),cm(y,b[i]))));
const minor=(A,i,j)=>A.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j));
const det=A=>A.length===1?A[0][0]:A[0].reduce((v,x,j)=>ca(v,cm(j%2?cn(x):x,det(minor(A,0,j)))),c());
const adj=A=>A.map((r,i)=>r.map((_,j)=>{let x=det(minor(A,j,i));return (i+j)%2?cn(x):x}));
const J=I(4).map((_,i)=>I(4)[(i+2)%4]),pair=(z,s)=>z.reduce((a,x,i)=>ca(a,cm(cj(x),s[(i+2)%4])),c()),form=(z,Q)=>z.reduce((a,x,i)=>ca(a,cm(cj(x),mv(Q,z)[i])),c());
const Q=[J,...idx(4).map(()=>idx(4).map(()=>idx(4).map(()=>c())))];Q[1][2][2]=Q[1][3][3]=c(1);Q[2][2][3]=Q[2][3][2]=c(1);Q[3][2][3]=c(0,-1);Q[3][3][2]=c(0,1);Q[4][2][2]=c(1);Q[4][3][3]=c(-1);
const check=(ok,label)=>{if(!ok)throw Error(label)},ecv=v=>v.map(x=>c(...x)),bits=x=>x===0n?0:(x<0n?-x:x).toString(2).length;
const Fs=data.geometry.frames.map(F=>{const S=F.sources.map(ecv),Y=ecv(F.Y),hs=S.map(s=>pair(Y,s));check(hs.every(x=>!cz(x)),"normalizer");const C=S.map((s,i)=>s.map((_,j)=>cm(s[(j+2)%4],hs.reduce((a,h,k)=>k===i?a:cm(a,h),c(1)))));const d=det(C);check(!cz(d),"rank");const B=adj(C);check(me(mm(B,C),I(4).map(r=>r.map(x=>cm(x,d)))),"adj");return {C,B,d,QR:Q.map(q=>mm(mm(dag(B),tr(q)),B))}});
const states=[...data.geometry.scene.map(s=>s.Z),...data.histories.map(s=>s.Z)].map(ecv);let counts={rankAndAdjugate:Fs.length,representedStateRecovery:0,hermitianForms:0,frameTransitions:0,independentSourceGauge:0};let sizes=[];
for(let i=0;i<Fs.length;i++){let F=Fs[i],maxBits=0,minExp=0,maxExp=0;
for(let z of states){let r=mv(F.C,z.map(cj)),rec=mv(F.B,r).map(cj);check(ve(rec,z.map(v=>cm(v,cj(F.d)))),"exact recovery");counts.representedStateRecovery++;
for(let k=0;k<Q.length;k++){check(ce(form(r,F.QR[k]),cm(form(z,Q[k]),cm(cj(F.d),F.d))),"form");counts.hermitianForms++}
for(let G of Fs){check(same(mv(mm(G.C,F.B),r),mv(G.C,z.map(cj))),"transition");counts.frameTransitions++}
for(let v of r)for(let x of v){maxBits=Math.max(maxBits,bits(x[0]));minExp=Math.min(minExp,x[1]);maxExp=Math.max(maxExp,x[1])}
}
let source=data.geometry.frames[i],S=source.sources.map(ecv),Y=ecv(source.Y),gS=S.map((s,j)=>s.map(v=>cm(v,c(j+1,2-j)))),gY=Y.map(v=>cm(v,c(2,-3))),hs=gS.map(s=>pair(gY,s)),C2=gS.map((s,j)=>s.map((_,k)=>cm(s[(k+2)%4],hs.reduce((a,h,l)=>l===j?a:cm(a,h),c(1)))));for(let z of states){check(same(mv(C2,z.map(cj)),mv(F.C,z.map(cj))),"gauge");counts.independentSourceGauge++}
sizes.push({frame:i,maxNumeratorBits:maxBits,minBinaryExponent:minExp,maxBinaryExponent:maxExp})
}
// Four noncommuting exact SU(2,2) shears, alternating upper and lower.
function shear(lower,t,sign=1){let A=I(4),k=mul(t,D(BigInt(sign)));let K=[[[zero,k],[neg(k),k]],[[k,k],[zero,neg(k)]]];for(let i=0;i<2;i++)for(let j=0;j<2;j++)A[i+(lower?2:0)][j+(lower?0:2)]=K[i][j];return A}
const nc=(a,b)=>[a,b],na=(a,b)=>[a[0]+b[0],a[1]+b[1]],nm=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],nmv=(A,v)=>A.map(r=>r.reduce((a,x,i)=>na(a,nm(x,v[i])),[0,0]));
function nmat(A){return A.map(r=>r.map(v=>v.map(x=>Number(x[0])*2**x[1])))}
function proj(a,b){if(!a.flat().every(Number.isFinite)||!b.flat().every(Number.isFinite))return null;let an=Math.hypot(...a.flat()),bn=Math.hypot(...b.flat());if(!Number.isFinite(an)||!Number.isFinite(bn)||an===0||bn===0)return null;let x=a.map(v=>v.map(t=>t/an)),y=b.map(v=>v.map(t=>t/bn)),e=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let a=nm(x[i],y[j]),b=nm(x[j],y[i]);e+=(a[0]-b[0])**2+(a[1]-b[1])**2}return Math.sqrt(e)}
const p=[c(.375,.125),c(-.25,.5)],nullZ=[cm(c(0,1),p[0]),cm(c(0,2),p[1]),...p];check(cz(pair(nullZ,nullZ)),"initial null");let chain=[];
for(let k of [10,26,53,100,500,1000]){
let t=D(1n,k),t2=D(1n,k+1),ts=[t,t2,D(3n,k),t],dirs=[true,false,true,false],steps=ts.map((v,i)=>shear(dirs[i],v)),rev=ts.map((v,i)=>shear(dirs[i],v,-1)).reverse();
let z=nullZ,fn=nmat([nullZ])[0],a=fn,valid=true,maxBits=0;
for(let M of steps){check(me(mm(mm(dag(M),J),M),J),"shear isometry");z=mv(M,z);check(cz(pair(z,z)),"exact null");maxBits=Math.max(maxBits,...z.flat().map(x=>bits(x[0])));a=nmv(nmat(M),a)}
for(let M of rev){z=mv(M,z);a=nmv(nmat(M),a)}
check(ve(z,nullZ),"chain inverse");chain.push({scaleExponent:k,exactNullAfterEachStep:true,exactInverse:true,binary64RoundTripProjectiveError:proj(a,fn),binary64Finite:a.flat().every(Number.isFinite),maxExactMantissaBits:maxBits})
}
return {states:states.length,counts,referenceCoordinateSize:sizes,chain,qualification:"Reference frames reconstructed from exact represented source and Y components, common denominator clearing, no rounded inverses. Exact finite represented states, not exact physical geometry. Each upper/lower shear is a structured SU(2,2) generator; binary64 sequential evaluation compared against exact dyadic chain. No physical radiance transform."}
}
const fs=require('node:fs'),path=require('node:path'); console.log(JSON.stringify(exactFrameLab(JSON.parse(fs.readFileSync(path.join(__dirname,'../M19/results.json'),'utf8'))),null,2));
