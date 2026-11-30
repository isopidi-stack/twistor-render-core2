/* M19 exact algebraic verification: node exact.js */
function exactLab(){
const z=(a=0n,b=0n)=>[BigInt(a),BigInt(b)],add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[0],-x[1]],sub=(x,y)=>add(x,neg(y)),mul=(x,y)=>[x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]],cj=x=>[x[0],-x[1]],zero=x=>x[0]===0n&&x[1]===0n,eq=(x,y)=>zero(sub(x,y));
const mv=(A,x)=>A.map(r=>r.reduce((t,b,j)=>add(t,mul(b,x[j])),z())),mm=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((t,b,k)=>add(t,mul(b,B[k][j])),z()))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),H=A=>tr(A).map(r=>r.map(cj)),I=k=>Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>z(i===j?1:0))),minor=(A,i,j)=>A.filter((_,r)=>r!==i).map(r=>r.filter((_,k)=>k!==j));
const det=A=>A.length===1?A[0][0]:A[0].reduce((v,x,j)=>add(v,mul(j%2?neg(x):x,det(minor(A,0,j)))),z());
const adj=A=>A.map((r,i)=>r.map((_,j)=>{let d=det(minor(A,j,i));return (i+j)%2?neg(d):d}));
const pair=(x,y)=>x.reduce((v,w,i)=>add(v,mul(cj(w),y[(i+2)%4])),z()),form=(x,Q)=>H(x.map(v=>[v]))[0].reduce((v,w,i)=>add(v,mul(w,mv(Q,x)[i])),z());
const same=(x,y)=>x.some(w=>!zero(w))&&y.some(w=>!zero(w))&&x.every((w,i)=>x.every((v,j)=>eq(mul(w,y[j]),mul(v,y[i]))));
const equal=(A,B)=>A.every((r,i)=>r.every((v,j)=>eq(v,B[i][j]))),J=I(4).map((_,i)=>I(4)[(i+2)%4]),S=[[1,1,0,1],[2,3,0,1],[1,0,1,0],[0,1,0,1]].map(r=>r.map(v=>z(v))),Y=[z(0,1),z(0,1),z(1),z(1)];
function shear(lower,u,v,w){let M=I(4),K=[[z(0,u),z(-w,v)],[z(w,v),z(0,-u)]];for(let i=0;i<2;i++)for(let j=0;j<2;j++)M[i+(lower?2:0)][j+(lower?0:2)]=K[i][j];return M}
const group=[I(4),shear(true,1,2,1),mm(shear(false,1,-1,2),shear(true,-1,1,1))];
const pairs=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)pairs.push([i,j]);const idx=(i,j)=>pairs.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
const lift=r=>pairs.map(([i,j])=>mul(r[i],r[j]));
function sym2(M){return pairs.map(([i,j])=>pairs.map(([a,b])=>a===b?mul(M[i][a],M[j][a]):add(mul(M[i][a],M[j][b]),mul(M[i][b],M[j][a]))))}
const assert=(ok,label)=>{if(!ok)throw Error(label)};
const fs=group.map(M=>{assert(equal(mm(mm(H(M),J),M),J),"J isometry");let ss=S.map(v=>mv(M,v)),yy=mv(M,Y),ys=ss.map(s=>pair(yy,s));assert(ys.every(x=>!zero(x)),"references");let C=ss.map((s,i)=>s.map((_,j)=>mul(s[(j+2)%4],ys.reduce((v,w,k)=>k===i?v:mul(v,w),z(1)))));let d=det(C),B=adj(C);assert(!zero(d),"rank");assert(equal(mm(B,C),I(4).map(r=>r.map(x=>mul(x,d)))),"adj");return {C,B,d,Q:mm(mm(H(B),tr(J)),B)}});
let states=[];for(let k=-3;k<=3;k++){let L=[[z(0,1),z()],[z(),z(0,2)],[z(k),z()],[z(),z(1)]];for(let p of [[z(1),z()],[z(),z(1)],[z(1),z(2,3)],[z(1,-2),z(-3,1)]])for(let M of group)states.push(mv(mm(M,L),p))}
states.push(...S,[z(1),z(),z(),z()],[z(),z(),z(1),z()],[z(1),z(),z(1),z()]);
let counts={fullCP3Recovery:0,nullAndNonNullHermitianIdentity:0,complexProjectiveGauge:0,quadraticLiftRecovery:0,quadraticVeroneseMinor:0,frameTransition:0,symmetricSquareCovariance:0,liftCocycle:0,phaseLossCounterexample:0};
for(let Z of states){let R=fs.map(f=>mv(f.C,Z.map(cj)));for(let i=0;i<3;i++){let f=fs[i],r=R[i],v=lift(r);assert(same(Z,mv(f.B,r).map(cj)),"recover");counts.fullCP3Recovery++;
 let d2=mul(cj(f.d),f.d);assert(eq(form(r,f.Q),mul(d2,pair(Z,Z))),"metric");counts.nullAndNonNullHermitianIdentity++;
 assert(same(r,mv(f.C,Z.map(w=>cj(mul(z(2,-3),w))))),"scale");counts.complexProjectiveGauge++;
 for(let k=0;k<4;k++)if(!zero(r[k])){assert(same(r,Array.from({length:4},(_,j)=>v[idx(k,j)])),"lift pivot");counts.quadraticLiftRecovery++;}
 for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let u=0;u<4;u++)for(let w=u+1;w<4;w++){assert(eq(mul(v[idx(a,u)],v[idx(b,w)]),mul(v[idx(a,w)],v[idx(b,u)])),"rank-one");counts.quadraticVeroneseMinor++;}
 for(let j=0;j<3;j++){let T=mm(fs[j].C,f.B),ST=sym2(T);assert(same(R[j],mv(T,r)),"transition");counts.frameTransition++;assert(same(lift(R[j]),mv(ST,v)),"lift covariance");counts.symmetricSquareCovariance++;
 for(let k=0;k<3;k++){let T2=mm(fs[k].C,fs[j].B),Td=mm(fs[k].C,f.B);assert(same(mv(sym2(Td),v),mv(sym2(T2),mv(ST,v))),"lift cocycle");counts.liftCocycle++;}
 }
 }}
for(let f of fs){let a=[z(1),z(1),z(),z()],b=[z(1),z(0,1),z(),z()];let Za=mv(f.B,a).map(cj),Zb=mv(f.B,b).map(cj);assert(!same(Za,Zb)&&a.every((v,i)=>eq(mul(v,cj(v)),mul(b[i],cj(b[i])))),"phase loss");counts.phaseLossCounterexample++}
return {states:states.length,referenceFrames:fs.length,counts,qualification:"Exact Gaussian-integer arithmetic; C and B use common homogeneous factors, Hermitian identity includes squared determinant scale. Non-null states included deliberately."}
}
console.log(JSON.stringify(exactLab(),null,2));
