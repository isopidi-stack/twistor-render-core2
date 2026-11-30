/* Standalone reference regression suite. node selftest.js */
function test(engine){
const a=engine(),q=a.Q,c=a.C,z=c(),one=c(q(1n)),eq=(x,y)=>a.stringify(x)===a.stringify(y),check=(b,k)=>{if(!b)throw Error(k);counts[k]=(counts[k]||0)+1},reject=(f,k)=>{let ok=false;try{f()}catch(e){ok=true}check(ok,k)},counts={};
const v=(...x)=>x.map(n=>q(BigInt(n))),cv=(...x)=>v(...x).map(y=>c(y));
for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++){let X=a.event(v(x,y,3),q(2n)),L=a.plane(X),p=[c(q(BigInt(x+5)),q(BigInt(y))),c(q(2n),q(1n))],Z=a.ray(X,p),d=a.direction(p);
check(a.nullPlane(L)&&a.nullRay(Z),"incidence");
check(eq(a.recoverEvent(L).xyz,v(x,y,3))&&a.qe(a.recoverEvent(L).t,q(2n)),"event recovery");
let t=q(3n),P=v(x,y,3).map((n,i)=>a.qa(n,a.qm(t,d[i]))),Z2=a.ray(a.event(P,q(5n)),p);
check(eq(Z,Z2),"future null propagation");
let pl=a.plucker(L);for(let i=0;i<6;i++)if(!a.ce(pl[i],z)){let ch=a.chart(L,i);check(a.same(pl,a.plucker(ch.plane)),"chart transition")}
let M=a.translation(v(4,-2,1),q(7n)),NL=a.mm(M,L);
check(a.me(a.mm(a.mm(a.dag(M),a.J),M),a.J)&&eq(a.recoverEvent(NL).xyz,v(x+4,y-2,4)),"translation");
}
let X=a.event(v(0,0,1)),K=a.H(v(0,0,1)),S=a.shear(K,true),L=a.mm(S,a.plane(X));check(a.nullPlane(L),"boundary rank");reject(()=>a.recoverEvent(L),"finite chart boundary rejection");check(a.same(a.plucker(a.mm(a.inv(S),L)),a.plucker(a.plane(X))),"boundary inverse");
const refs=a.eye(4),Y=cv(1,1,1,1),f=a.frame(refs,Y),f2=a.frame(refs.map(s=>a.mv(S,s)),a.mv(S,Y));
for(let i=1;i<=12;i++){let Z=a.ray(a.event(v(i,-i,2)),[c(q(1n),q(BigInt(i))),c(q(2n))]),r=a.relation(Z,f),r2=a.relation(Z,f2);
check(eq(a.unrelation(r,f),Z)&&eq(a.unrelation(r2,f2),Z),"relational inverse");
check(eq(a.mv(a.mm(f2.C,f.B),r),r2),"relational cocycle");
let G=a.metric(a.J,f2);check(a.ce(a.mv(G,r2).reduce((s,x,j)=>a.ca(s,a.cm(a.cc(r2[j]),x)),z),a.h(Z,Z)),"transported form");
for(let d of [2,3,4,6,8,10])check(a.same(a.recoverLift(a.lift(r,d)),r),"Veronese recovery");
let l=a.lift(r,2);l.values[0]=a.ca(l.values[0],one);reject(()=>a.recoverLift(l),"invalid lift rejected");
let T=a.crossRatio(Z,Y,cv(1,2,1,1),cv(2,1,1,2)),tt=a.crossRatio(...[Z,Y,cv(1,2,1,1),cv(2,1,1,2)].map(x=>a.mv(S,x)));check(a.qe(T,tt),"cross-ratio covariance")
}
let Z=a.ray(a.event(v(1,2,3)),[one,c(q(2n))]);for(let k of [10,53,100,500,1000]){let s=a.shear(a.H([q(1n<<BigInt(k)),q(0n),q(0n)])),l=a.shear(a.H([q(0n),q(1n<<BigInt(k)),q(0n)]),true),chain=[s,l,s,l],out=a.transportChain(Z,chain);check(a.nullRay(out)&&eq(a.reverseChain(out,chain),Z),"extreme chain");let h=a.dualHistory(Z,Y,chain);check(h.pairings.every(x=>a.ce(x,h.pairings[0])),"dual pairing")}
let A=[[c(q(2n)),z],[z,c(q(1n,2n))]],boost=a.lorentz(A,[one,z]);check(a.qe(boost.doppler,q(1n,4n)),"active Doppler");
let shift=[[z,z,z,z],[one,z,z,z],[z,one,z,z],[z,z,one,z]],obs=a.observerClosure([cv(0,0,0,1)],[shift]);check(obs.dimension===4,"future observer closure");check(a.observerClosure([cv(1,0,0,0)],[shift]).dimension===1,"stable invisible subspace");
for(let quat of [[0n,0n,0n,1n],[1n,2n,3n,4n],[-9n,2n,-3n,5n],[1n,0n,1n,0n],[123456789n,-293847n,7n,2147483647n]]){
let p=a.pose(quat.map(x=>q(x)),v(1,-2,3)),b=a.mm(a.mm(a.dag(p.M),a.J),p.M);
check(a.me(b,a.ms(a.J,p.n))&&a.me(a.mm(p.N,p.M),a.ms(a.eye(4),p.n)),"pose identities");
let local=a.event(v(2,3,-4)),world=a.recoverEvent(a.mm(p.M,a.plane(local))).xyz,expected=p.R.map((row,i)=>row.reduce((s,x,j)=>a.qa(s,a.qm(x,v(2,3,-4)[j])),p.b[i]));check(eq(world,expected),"pose rigid action");
for(let x=-3;x<=3;x++)for(let y=-3;y<=3;y++)for(let z=-3;z<=3;z++){let P=[BigInt(x),BigInt(y),BigInt(z)],anchor=[10n,-20n,30n],e=a.encodeLocal(P,anchor,quat);check(e.rho.every(x=>x>=-1n&&x<=1n)&&eq(a.decodeLocal(a.decodeState(a.encodeState(e)),anchor,quat),P),"rational local roundtrip")}
let cam={...p,K:[q(400n),q(401n),q(240n),q(320n)]};for(let u of [0,120,479])for(let v of [0,320,639]){let P=a.predictDepth(35000n,u,v,cam,100000n);P[1]+=2n;let e=a.encodeDepth(P,u,v,cam,100000n);check(eq(a.decodeDepth(a.decodeState(a.encodeState(e)),u,v,cam,100000n),P),"ray-depth residual replay")}
}
let a0=Array.from({length:3*4*5*6},(_,i)=>BigInt((i*i+5*i)%73-36));for(let axes of [[],[0],[1],[2],[2,1],[0,2],[2,1,0]])check(eq(a.differences(a.differences(a0,[3,4,5,6],axes),[3,4,5,6],axes,true),a0),"mixed differences");
let residual=[-1n,0n,1n,-(1n<<80n),1n<<90n,0n,-2n];check(eq(a.unpackResidual(a.packResidual(residual)),residual),"escape replay");let bad=a.packResidual([0n]);bad.bytes[0]|=64;reject(()=>a.unpackResidual(bad),"padding rejection");
let P=[[0n,0n,0n],[300n,0n,0n],[600n,0n,0n],[0n,0n,0n]],g=a.cliqueGroups(P,[0,1,2,0],[[0,1],[1,2],[0,3]],400n);check(eq(g.members,[[0,1],[2],[3]])&&eq(a.decodeGroups(a.decodeState(a.encodeState(g))),P),"nontransitive group");
check(eq(a.hierarchyAddress([-1n,3200n,201n],[0n,0n,0n]),[[-1n,1n,0n],[-1n,4n,0n],[-1n,16n,1n]]),"hierarchy floor");
check(a.visibility({status:"front",depth:q(10n)},[q(3n),q(4n)],q(1n))==="occlusion_candidate","visibility");
check(a.exactAdmission(q(1n,3n),q(333n,1000n),q(1n,1000n)),"admission");
let src={center:[q(0n),q(0n),q(2n)],axis:v(0,0,1),width:q(1n,3n),length:q(1n,2n),weight:q(3n),color:v(0,1,1)},src2={...src,center:[q(1n,4n),q(0n),q(5n,2n)],color:[q(1n),q(1n,2n),q(0n)]},E=a.event(v(0,0,0)),p=[one,z];
let O=a.observe(E,p,[src],{intervals:4,end:q(4n)}),F=1n<<192n,br=O.history.intervals.map(r=>r.map(BigInt));
check(br[1].every(x=>x===0n)&&br[2][0]+br[0][0]<=F&&br[2][1]+br[0][1]>=F,"constant source optical identity");
let o=a.observe(E,p,[src,src2],{intervals:4,end:q(4n)}),ref=a.refineObservation(o,[src,src2],{intervals:16,end:q(4n)});check(ref.intersection.every((v,i)=>BigInt(v[1])-BigInt(v[0])<=BigInt(o.history.intervals[i][1])-BigInt(o.history.intervals[i][0])),"persistent refinement");
reject(()=>a.refineObservation(o,[src],{intervals:16,end:q(4n)}),"different optical expression rejected");
// Independent dense midpoint optical integration (noncertifying diagnostic only).
let tr=1,em=[0,0,0],N=32768,step=4/N;
for(let i=0;i<N;i++){let s=(i+.5)*step,c1=3*Math.exp(-2*(s-2)**2),c2=3*Math.exp(-.5*(.25**2*9+(s-2.5)**2*4)),alpha=c1+c2,t=Math.exp(-alpha*step);for(let j=0;j<3;j++)em[j]+=tr*(1-t)*(c1*[0,1,1][j]+c2*[1,.5,0][j])/alpha;tr*=t}
let numerical=[tr,...em],bounds=ref.current.history.approximateEndpoints;check(numerical.every((x,i)=>i===0?Math.abs(x-bounds[i][0])<1e-7:x>=bounds[i][0]&&x<=bounds[i][1]),"numerical optical diagnostic");
let spins=[];for(let y=-2;y<=2;y++)for(let x=-2;x<=2;x++)spins.push([one,c(q(BigInt(x),20n),q(BigInt(y),20n))]);
let frame=a.renderFrame(E,spins,[src],5,5,{intervals:4,end:q(4n)});check(frame.unresolved===0&&frame.pixels.length===25&&frame.observations.every(x=>a.nullRay(x.Z)),"bounded render");
let copy=a.decodeState(a.encodeState(frame));check(eq(frame,copy),"serialized render evidence");
let cam={...a.pose([q(0n),q(0n),q(0n),q(1n)],v(0,0,0)),K:[q(400n),q(400n),q(1n),q(1n)]},frames=[];
for(let t=0;t<3;t++){let xyz=[],rgb=[];for(let i=0;i<6;i++){let p=a.predictDepth(20000n+BigInt(i*7+t*3),i%3,Math.floor(i/3),cam,100000n);p[0]+=BigInt(i-2);xyz.push(p);rgb.push([BigInt(i),BigInt(t),100000n])}frames.push({id:t,timestamp:q(BigInt(t),30n),camera:cam,xyz,rgb})}
let capture=a.encodeCapture({width:3,height:2,frames,denominator:100000n}),restored=a.decodeCapture(a.decodeState(a.encodeState(capture)));
check(restored.frames.every((f,i)=>eq(f.xyz,frames[i].xyz)&&eq(f.rgb,frames[i].rgb)&&eq(f.timestamp,frames[i].timestamp)),"capture end-to-end");
let atlas=a.encodeAtlas(g.anchors,[{anchor:[0n,0n,0n],quaternion:[1n,2n,3n,4n]}],g.anchors.map(()=>0),g),decodedAtlas=a.decodeAtlas(a.decodeState(a.encodeState(atlas)));
check(eq(decodedAtlas.anchors,g.anchors)&&eq(decodedAtlas.observations,P),"atlas end-to-end");
return {counts,total:Object.values(counts).reduce((s,v)=>s+v,0),render:{width:5,height:5,unresolved:frame.unresolved,pixels:frame.pixels},mixedOptical:{coarse:o.history.widths,refined:ref.current.history.widths,numerical},qualification:"Internal finite synthetic controls, exact rational identities and bounded static model; midpoint diagnostic is not an independent rigorous oracle. No workstation or commercial qualification."}
}
if(require.main===module)console.log(JSON.stringify(test(require('./argon.js').engine),null,2));module.exports={test};
