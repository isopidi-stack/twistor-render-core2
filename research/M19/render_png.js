/* M19 numerical experiment; run with Node.js: node experiment.js > results.json. */
function laboratory(){
const c=(r=0,i=0)=>[r,i],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],cj=a=>[a[0],-a[1]],abs=a=>Math.hypot(...a),div=(a,b)=>mul(a,cj(b)).map(x=>x/(b[0]*b[0]+b[1]*b[1])),mv=(A,p)=>A.map(row=>row.reduce((v,x,i)=>add(v,mul(x,p[i])),c())),mm=(A,B)=>A.map(row=>B[0].map((_,j)=>row.reduce((v,x,k)=>add(v,mul(x,B[k][j])),c()))),tr=A=>A[0].map((_,j)=>A.map(r=>r[j])),dag=A=>tr(A).map(r=>r.map(cj)),id=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>c(i===j?1:0))),pair=(z,s)=>z.reduce((v,x,i)=>add(v,mul(cj(x),s[(i+2)%4])),c()),norm=p=>Math.hypot(...p.flat()),project=(p,q)=>{let e=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)e+=abs(sub(mul(p[i],q[j]),mul(p[j],q[i])))**2;return Math.sqrt(e)/(norm(p)*norm(q))};
function inv(A){let a=A.map((r,i)=>[...r,...id(A.length)[i]]),n=A.length;for(let k=0;k<n;k++){let p=k;for(let i=k+1;i<n;i++)if(abs(a[i][k])>abs(a[p][k]))p=i;[a[k],a[p]]=[a[p],a[k]];if(abs(a[k][k])===0)throw Error('rank');let d=a[k][k];a[k]=a[k].map(x=>div(x,d));for(let i=0;i<n;i++)if(i!==k){let f=a[i][k];a[i]=a[i].map((x,j)=>sub(x,mul(f,a[k][j])))}}return a.map(r=>r.slice(n))}
const J=id(4).map((_,i)=>id(4)[(i+2)%4]);
const S=[[1,1,0,1],[2,3,0,1],[1,0,1,0],[0,1,0,1]].map(r=>r.map(x=>c(x))),Y=[c(0,1),c(0,1),c(1),c(1)];
function shear(lower,a,b,d){let M=id(4),K=[[c(0,a),c(-d,b)],[c(d,b),c(0,-a)]];for(let i=0;i<2;i++)for(let j=0;j<2;j++)M[i+(lower?2:0)][j+(lower?0:2)]=K[i][j];return M}
const Q=[J,...Array.from({length:4},()=>Array.from({length:4},()=>Array.from({length:4},()=>c())))];Q[1][2][2]=Q[1][3][3]=c(1);Q[2][2][3]=Q[2][3][2]=c(1);Q[3][2][3]=c(0,-1);Q[3][3][2]=c(0,1);Q[4][2][2]=c(1);Q[4][3][3]=c(-1);
const frames=[id(4),shear(true,.25,.4,.3),mm(shear(false,.3,-.2,.15),shear(true,-.2,.15,.2))].map(M=>{let ss=S.map(s=>mv(M,s)),yy=mv(M,Y),C=ss.map(s=>s.map((_,j)=>div(s[(j+2)%4],pair(yy,s)))),B=inv(C);return {C,B,ss,yy,QR:Q.map(q=>mm(mm(dag(B),tr(q)),B))}});
function form(r,Q){let out=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)out+=mul(mul(cj(r[i]),Q[i][j]),r[j])[0];return out}
function dirR(r,F){let n=form(r,F.QR[1]);return F.QR.slice(2).map(q=>form(r,q)/n)}
function dot(a,b){return a.reduce((v,x,i)=>v+x*b[i],0)}
const scale=(a,k)=>a.map(x=>x*k),plus=(a,b)=>a.map((x,i)=>x+b[i]),minus=(a,b)=>plus(a,scale(b,-1)),unit=a=>scale(a,1/Math.hypot(...a)),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function spin(d){let [x,y,z]=d;if(z>=0){let a=Math.sqrt((1+z)/2);return [c(a),c(x/(2*a),y/(2*a))]}let b=Math.sqrt((1-z)/2);return [c(x/(2*b),-y/(2*b)),c(b)]}
function direction(p){let [a,b]=p,n=abs(a)**2+abs(b)**2,v=mul(cj(a),b);return [2*v[0]/n,2*v[1]/n,(abs(a)**2-abs(b)**2)/n]}
function encode(o,p){let [x,y,z]=o,om=mv([[c(z),c(x,-y)],[c(x,y),c(-z)]],p).map(v=>mul(c(0,1),v));return [...om,...p]}
const scene=Array.from({length:48},(_,k)=>{let th=k*2*Math.PI/48,R=k%2?.66:.43,u=c(R*Math.cos(th),R*Math.sin(th)),p=[c(1),div(u,c(0,1+Math.sqrt(1-R*R)))],a=direction(p),o=[...u,0],w=scale(k%2?[1,.53,.055]:[.04,.85,1],.11*(.62+.31*Math.cos(th-.37)+.07*Math.sin(3*th+.2)));return {o,a,w,Z:encode(o,p)}});
function camera(theta){let e=(15+33*Math.sin(theta))*Math.PI/180,roll=24*Math.sin(2*theta+.2)*Math.PI/180,distance=4.79+.30*Math.cos(2*theta),o=scale([Math.cos(e)*Math.cos(theta),Math.cos(e)*Math.sin(theta),Math.sin(e)],distance),f=unit(scale(o,-1)),r=unit(cross(f,[0,0,1])),u=cross(r,f);return {o,f,r:plus(scale(r,Math.cos(roll)),scale(u,Math.sin(roll))),u:plus(scale(r,-Math.sin(roll)),scale(u,Math.cos(roll)))}}
const width=.038,len=.62,iv=1/(width*width),dv=1/(len*len)-iv;
function metric(a,b,axis){return iv*dot(a,b)+dv*dot(a,axis)*dot(b,axis)}
// Regularized incomplete gamma Q(1/2,x^2): series near zero, continued fraction in the tail.
function erfc(x){if(x<0)return 2-erfc(-x);if(x===0)return 1;if(x>27)return 0;let z=x*x,g=Math.exp(-z+Math.log(z)/2-.5*Math.log(Math.PI));if(z<1.5){let term=2,sum=term;for(let k=1;k<200;k++){term*=z/(k+.5);sum+=term;if(Math.abs(term)<Math.abs(sum)*2e-16)break}return 1-g*sum}let b=z+.5,C=1e300,D=1/b,h=D;for(let k=1;k<200;k++){let an=-k*(k-.5);b+=2;D=an*D+b;if(Math.abs(D)<1e-300)D=1e-300;C=b+an/C;if(Math.abs(C)<1e-300)C=1e-300;D=1/D;let f=D*C;h*=f;if(Math.abs(f-1)<2e-15)break}return g*h}
function integral(d,o,s){let v=minus(o,s.o),A=metric(d,d,s.a),B=metric(d,v,s.a),res=minus(v,scale(d,B/A)),perp=metric(res,res,s.a);return Math.sqrt(Math.PI/(2*A))*Math.exp(-perp/2)*erfc(B/Math.sqrt(2*A))}
function integrate(d,o,keep=false){let rgb=[0,0,0],values=[];for(let s of scene){let a=integral(d,o,s);if(keep)values.push(a);for(let k=0;k<3;k++)rgb[k]+=a*s.w[k]}return {rgb,values}}
function quadrature(d,o,s){let v=minus(o,s.o),A=metric(d,d,s.a),B=metric(d,v,s.a),p=-B/A,sd=1/Math.sqrt(A),lo=Math.max(0,p-12*sd),hi=Math.max(0,p+12*sd);if(hi<=lo)return 0;let n=1024,h=(hi-lo)/n,sum=0;for(let i=0;i<=n;i++){let z=plus(v,scale(d,lo+i*h));sum+=(i===0||i===n?1:i%2?4:2)*Math.exp(-.5*metric(z,z,s.a))}return sum*h/3}
const disp=x=>Math.round(Math.pow(Math.max(0,Math.min(1,1-Math.exp(-13*Math.max(0,x)))),.65)*255);
const N=160,records=[],images=[],histories=[];let maxRecover=0,maxFrameTransition=0,maxGauge=0,maxNull=0,maxDirection=0,maxSourceDirection=0,maxQuad=0,maxSourceRecover=0;
for(const s of scene)for(const F of frames){let r=mv(F.C,s.Z.map(cj));maxSourceDirection=Math.max(maxSourceDirection,...minus(dirR(r,F),s.a).map(Math.abs));maxSourceRecover=Math.max(maxSourceRecover,project(s.Z,mv(F.B,r).map(cj)))}
for(let k=0;k<3;k++){let cam=camera(k*2*Math.PI/3),pix=new Uint8Array(N*N*3),framePix=frames.map(()=>new Uint8Array(N*N*3)),rec={camera:k,maxRadianceError:[0,0,0],maxIndividualIntegralError:[0,0,0],rgbDifferences:[0,0,0],maxRadiance:0};let brightest=-1,bright;
for(let y=0;y<N;y++)for(let x=0;x<N;x++){let u=((x+.5)*2/N-1)*.43,v=(1-(y+.5)*2/N)*.43,d=unit(plus(cam.f,plus(scale(cam.r,u),scale(cam.u,v)))),z=encode(cam.o,spin(d)),ref=integrate(d,cam.o,true),idx=(y*N+x)*3,rs=frames.map(F=>mv(F.C,z.map(cj)));
for(let j=0;j<3;j++)pix[idx+j]=disp(ref.rgb[j]);let b=Math.max(...ref.rgb);rec.maxRadiance=Math.max(rec.maxRadiance,b);if(b>brightest){brightest=b;bright={x,y,d,z,rs,ref}}
for(let f=0;f<frames.length;f++){let F=frames[f],r=rs[f],dr=dirR(r,F),recZ=mv(F.B,r).map(cj);maxRecover=Math.max(maxRecover,project(z,recZ));maxNull=Math.max(maxNull,Math.abs(form(r,F.QR[0]))/(norm(z)**2));maxDirection=Math.max(maxDirection,...minus(dr,d).map(Math.abs));let obs=integrate(dr,cam.o,true);rec.maxRadianceError[f]=Math.max(rec.maxRadianceError[f],...minus(obs.rgb,ref.rgb).map(Math.abs));rec.maxIndividualIntegralError[f]=Math.max(rec.maxIndividualIntegralError[f],...minus(obs.values,ref.values).map(Math.abs));for(let j=0;j<3;j++){let val=disp(obs.rgb[j]);framePix[f][idx+j]=val;if(val!==pix[idx+j])rec.rgbDifferences[f]++}if((x+y)%19===0){let g=c(2,-3),rg=mv(F.C,z.map(v=>cj(mul(g,v))));maxGauge=Math.max(maxGauge,project(r,rg));maxFrameTransition=Math.max(maxFrameTransition,project(r,mv(mm(F.C,frames[0].B),rs[0])))}}
}
let sum=scene.map(s=>quadrature(bright.d,cam.o,s));let rgb=[0,0,0];for(let i=0;i<48;i++)for(let j=0;j<3;j++)rgb[j]+=sum[i]*scene[i].w[j];maxQuad=Math.max(maxQuad,...minus(rgb,bright.ref.rgb).map(Math.abs));
histories.push({camera:k,pixel:[bright.x,bright.y],origin:cam.o,direction:bright.d,Z:bright.z,relationalCoordinates:bright.rs,sourceLineIntegrals:bright.ref.values,unquantizedRGB:bright.ref.rgb,independentQuadratureRGB:rgb});records.push(rec);images.push(framePix[1])
}
return {results:{size:N,views:3,sources:48,referenceFrames:3,rays:3*N*N,relationalEvaluations:9*N*N,maxRecover,maxFrameTransition,maxGauge,maxNull,maxDirection,maxSourceDirection,maxSourceRecover,maxQuad,records,erfcChecks:[0,1,2,5].map(x=>[x,erfc(x)])},images,histories,geometry:{scene,frames:frames.map(({C,B,ss,yy,QR})=>({C,B,sources:ss,Y:yy,QR})),width,length:len}};
}

const fs=require('node:fs'),zlib=require('node:zlib');
function png(rgb,n){
 const a=Buffer.alloc(n*(3*n+1));for(let i=0;i<n;i++)a.set(rgb.subarray(i*n*3,(i+1)*n*3),i*(3*n+1)+1);
 const be=n=>{let b=Buffer.alloc(4);b.writeUInt32BE(n>>>0);return b};
 const crc=b=>{let c=-1;for(let x of b){c^=x;for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0)}return (c^-1)>>>0};
 const ch=(name,data)=>{let b=Buffer.concat([Buffer.from(name),data]);return Buffer.concat([be(data.length),b,be(crc(b))])};
 return Buffer.concat([Buffer.from([137,80,78,71,13,10,26,10]),ch('IHDR',Buffer.concat([be(n),be(n),Buffer.from([8,2,0,0,0])])),ch('IDAT',zlib.deflateSync(a,{level:0})),ch('IEND',Buffer.alloc(0))]);
}
const result=laboratory();result.images.forEach((im,i)=>fs.writeFileSync('generated_view_'+i+'.png',png(im,result.results.size)));
