// Home by eye: the trip in 3D, the cloud of places the capsule could be, and the photos that shrink it.
(()=>{
const $=s=>document.querySelector(s),D=window.D,V=THREE.Vector3,K=1e-3,nf=n=>Math.round(n).toLocaleString("en-US"),EYE=0xffb347,NASA=0x7cc7ff;
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x)),ease=t=>{t=clamp(t,0,1);return t*t*(3-2*t)};
const day=t=>{const d=new Date((D.t0+t)*1e3);return `April ${d.getUTCDate()}, ${String(d.getUTCHours()).padStart(2,"0")}:${String(d.getUTCMinutes()).padStart(2,"0")}`};
const near=(A,t)=>{let a=0,b=A.length-1;while(b-a>1){const m=a+b>>1;A[m][0]<=t?a=m:b=m}return a};
const at3=(A,t)=>{const i=near(A,t),p=A[i],q=A[Math.min(i+1,A.length-1)],u=clamp((t-p[0])/((q[0]-p[0])||1),0,1);return new V(...[1,2,3].map(k=>(p[k]+(q[k]-p[k])*u)*K))};
const S=D.sessions,byS=S.map((_,k)=>D.photos.filter(p=>p.k===k)),name=k=>S[k].b==="moon"?"the Moon":"Earth",R=k=>S[k].b==="moon"?1737.4:6371;
const segP=S.map((_,k)=>D.track.filter(r=>r[1]===k)),segR=S.map((_,k)=>D.track2.filter(r=>r[1]===k));let seg=segP,radioOn=false;
// playback: photo sessions slow down to one photo at a time, the coasts between go quickly
const PER=2.6,plan=[];let T=0;S.forEach((s,k)=>{const n=byS[k].length*PER;plan.push({k,s:T,e:T+n,a:s.a,b:s.z,photo:true});T+=n;const b=k+1<S.length?S[k+1].a:D.end,h=Math.max(3.5,(b-s.z)/3600*.17);plan.push({k,s:T,e:T+h,a:s.z,b,photo:false});T+=h});
const TOTAL=T;let clock=0,playing=true,mode="trip",mine=null,fitK=null;
function where(c){
  const p=plan.find(p=>c<p.e)||plan[plan.length-1],u=clamp((c-p.s)/(p.e-p.s),0,1);let t=p.a+(p.b-p.a)*u,mean,L;
  const row=r=>[new V(r[2]*K,r[3]*K,r[4]*K),r.slice(5,14).map(x=>x*K)],mix=(A,B,w)=>[A[0].clone().lerp(B[0],w),A[1].map((x,i)=>x+(B[1][i]-x)*w)];
  if(p.photo){const f=u*byS[p.k].length,i=Math.min(byS[p.k].length-1,Math.floor(f)),q=byS[p.k][i];t=q.t;const after=row(seg[p.k][0]),w=ease(u*1.7);
    if(p.k===0){const big=[at3(D.true,t).multiplyScalar(0).add(new V(-60,-120,-60)),[190,0,0,0,190,0,0,0,190]];[mean,L]=mix(big,after,w)}else{const s=seg[p.k-1];[mean,L]=mix(row(s[s.length-1]),after,w)}
    return {p,t,mean,L,q,f:f-i,i}}
  const A=seg[p.k],i=near(A,t),B=A[Math.min(i+1,A.length-1)],w=clamp((t-A[i][0])/((B[0]-A[i][0])||1),0,1);[mean,L]=mix(row(A[i]),row(B),w);return {p,t,mean,L}}
const missAt=t=>{const k=S.findIndex((s,i)=>t>=s.z&&(i+1>=S.length||t<=S[i+1].a));if(k<0)return null;const A=seg[k],i=near(A,t),B=A[Math.min(i+1,A.length-1)],w=clamp((t-A[i][0])/((B[0]-A[i][0])||1),0,1);return A[i][14]+(B[14]-A[i][14])*w};

/* 3D */
const cv=$("#gl"),re=new THREE.WebGLRenderer({canvas:cv,antialias:true});re.autoClear=false;const sc=new THREE.Scene(),cam=new THREE.PerspectiveCamera(36,1,.05,6000),tl=new THREE.TextureLoader();
const mv=t=>at3(D.moon,t),n0=new V().crossVectors(mv(0),mv(3e5)).normalize();cam.up.copy(n0);
const sun=new V(...D.sun[near(D.sun,2e5)].slice(1));
const lit=(map,o)=>new THREE.ShaderMaterial({uniforms:{map:{value:map},night:{value:o||null},sun:{value:sun},two:{value:o?1:0}},vertexShader:"varying vec2 u;varying vec3 n;void main(){u=uv;n=normalize(mat3(modelMatrix)*normal);gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.);}",fragmentShader:"uniform sampler2D map,night;uniform vec3 sun;uniform float two;varying vec2 u;varying vec3 n;void main(){float s=dot(normalize(n),sun);vec3 c=pow(texture2D(map,u).rgb,vec3(.8))*1.3*smoothstep(-.06,.35,s);if(two>.5)c+=vec3(1.,.75,.4)*texture2D(night,u).r*(1.-smoothstep(-.1,.1,s))*.8;gl_FragColor=vec4(c+.018,1.);}"});
const earth=new THREE.Mesh(new THREE.SphereGeometry(6.371,64,48),lit(tl.load(EARTH.day),tl.load(EARTH.night))),moon=new THREE.Mesh(new THREE.SphereGeometry(1.7374,48,32),lit(tl.load("moon.jpg")));sc.add(earth,moon);
{const g=new THREE.BufferGeometry(),p=[],c=[];let s=7;const r=()=>(s=(s*16807)%2147483647)/2147483647;for(let i=0;i<2600;i++){const z=r()*2-1,a=r()*6.283,q=Math.sqrt(1-z*z),b=.25+.75*r()**5;p.push(q*Math.cos(a)*3000,q*Math.sin(a)*3000,z*3000);c.push(b,b,b*1.06)}g.setAttribute("position",new THREE.Float32BufferAttribute(p,3));g.setAttribute("color",new THREE.Float32BufferAttribute(c,3));sc.add(new THREE.Points(g,new THREE.PointsMaterial({size:1.6,sizeAttenuation:false,vertexColors:true})))}
const line=(pts,color,o,dash)=>{const g=new THREE.BufferGeometry().setFromPoints(pts),l=new THREE.Line(g,dash?new THREE.LineDashedMaterial({color,transparent:true,opacity:o,dashSize:3,gapSize:2.4}):new THREE.LineBasicMaterial({color,transparent:true,opacity:o}));if(dash)l.computeLineDistances();l.frustumCulled=false;sc.add(l);return l};
const pt=r=>new V(r[1]*K,r[2]*K,r[3]*K),trueL=line(D.true.map(pt),NASA,.95),moonL=line(D.moon.map(pt),0x9aa3ad,.28,true);
// the path as believed at the time, one line per stretch between sessions
const mk=G=>G.map(A=>line(A.map(r=>new V(r[2]*K,r[3]*K,r[4]*K)),EYE,1)),eyeP=mk(segP),eyeR=mk(segR);let eye=eyeP;const beam=line([new V,new V],0x9be28f,.9),hearing=t=>radioOn&&D.passes.some(([a,b])=>t>=a&&t<=b);
const N=1800,gs=[];{let s=99;const r=()=>(s=(s*16807)%2147483647)/2147483647,n=()=>Math.sqrt(-2*Math.log(r()+1e-9))*Math.cos(6.2832*r());for(let i=0;i<N;i++)gs.push([n(),n(),n()])}
const cg=new THREE.BufferGeometry();cg.setAttribute("position",new THREE.Float32BufferAttribute(new Float32Array(N*3),3));const cm=new THREE.PointsMaterial({color:EYE,size:2.4,sizeAttenuation:false,transparent:true,opacity:.6,depthWrite:false}),cloud=new THREE.Points(cg,cm);cloud.frustumCulled=false;sc.add(cloud);
const dotTex=(()=>{const c=document.createElement("canvas");c.width=c.height=64;const g=c.getContext("2d");g.fillStyle="#fff";g.beginPath();g.arc(32,32,26,0,7);g.fill();return new THREE.CanvasTexture(c)})();
const dot=(color,px)=>{const s=new THREE.Sprite(new THREE.SpriteMaterial({map:dotTex,color,sizeAttenuation:false,depthTest:false}));s.userData.px=px;s.renderOrder=5;sc.add(s);return s};
const dN=dot(NASA,11),dE=dot(EYE,11),sight=line([new V,new V],0xffffff,.55);
const label=(txt,color)=>{const c=document.createElement("canvas"),g=c.getContext("2d");c.width=512;c.height=72;g.font="600 44px Atkinson, sans-serif";g.fillStyle=color;g.textBaseline="middle";g.fillText(txt,4,38);const s=new THREE.Sprite(new THREE.SpriteMaterial({map:new THREE.CanvasTexture(c),sizeAttenuation:false,depthTest:false,transparent:true}));s.center.set(-.03,.5);s.userData.label=1;s.renderOrder=6;sc.add(s);return s};
let lE,lM;document.fonts.load("600 44px Atkinson").then(()=>{lE=label("Earth","#dfe6ee");lM=label("Moon","#dfe6ee")});
const nasaOn=()=>$("#nasa").checked;
/* camera: slow drift, drag to turn, wheel to zoom */
const view={yaw:-.42,tilt:1.12,zoom:1,look:new V(-140,-150,-80),dist:900};let drag=null;
const xAx=mv(3.6e5).normalize(),yAx=new V().crossVectors(n0,xAx);
cv.addEventListener("pointerdown",e=>{drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId)});cv.addEventListener("pointermove",e=>{if(!drag)return;view.yaw-=(e.clientX-drag[0])*.005;view.tilt=clamp(view.tilt+(e.clientY-drag[1])*.004,-1.4,1.45);drag=[e.clientX,e.clientY];dirty=true});cv.addEventListener("pointerup",()=>drag=null);
cv.addEventListener("wheel",e=>{if(!e.ctrlKey&&!e.metaKey&&mode==="trip"&&scrollY===0&&e.deltaY>0&&view.zoom>=2.2)return;e.preventDefault();view.zoom=clamp(view.zoom*Math.exp(e.deltaY*.0012),.05,2.4);dirty=true},{passive:false});
let dirty=true,first=true;
function goal(w){const mid=mv(3.6e5).multiplyScalar(.52);if(mode==="moon")return [mv(277000),74];if(mode==="ride")return [w.mean.clone(),clamp(w.L[0]*8,38,900)];return [mid,innerWidth<900?1150:760]}
function draw3(w){
  const r=cv.getBoundingClientRect(),d=Math.min(devicePixelRatio||1,2),W=Math.round(r.width*d),H=Math.round(r.height*d);if(cv.width!==W||cv.height!==H)re.setSize(r.width,r.height,false),re.setPixelRatio(d);
  const [g,ds]=goal(w),q=first?1:.07;view.look.lerp(g,q);view.dist+=(ds-view.dist)*q;first=false;
  const D3=view.dist*view.zoom,c=Math.cos(view.tilt),pos=view.look.clone().addScaledVector(xAx,D3*c*Math.cos(view.yaw-1.2)).addScaledVector(yAx,D3*c*Math.sin(view.yaw-1.2)).addScaledVector(n0,D3*Math.sin(view.tilt));
  cam.position.copy(pos);cam.near=D3/200;cam.far=8000;cam.aspect=r.width/r.height;cam.lookAt(view.look);
  if(innerWidth>900)cam.setViewOffset(r.width,r.height,r.width*.165,r.height*.045,r.width,r.height);else cam.clearViewOffset();cam.updateProjectionMatrix();
  const t=w.t,m=mv(mode==="moon"?277000:t);moon.position.copy(mv(t));{const x=mv(t).multiplyScalar(-1).normalize(),z=n0,y=new V().crossVectors(z,x).normalize();const M=new THREE.Matrix4().makeBasis(x,new V().crossVectors(x,y).normalize(),y.clone().negate());moon.quaternion.setFromRotationMatrix(M)}
  const gm=(280.46062+360.98564737*((D.t0+t)/86400+2440587.5-2451545))*Math.PI/180;earth.quaternion.setFromAxisAngle(new V(0,0,1),gm).multiply(new THREE.Quaternion().setFromAxisAngle(new V(1,0,0),Math.PI/2));
  const L=w.L,P=cg.attributes.position,a=P.array;gs.forEach(([x,y,z],i)=>{a[3*i]=w.mean.x+L[0]*x+L[1]*y+L[2]*z;a[3*i+1]=w.mean.y+L[3]*x+L[4]*y+L[5]*z;a[3*i+2]=w.mean.z+L[6]*x+L[7]*y+L[8]*z});P.needsUpdate=true;
  const tr=at3(D.true,t);dN.position.copy(tr);dE.position.copy(w.mean);dN.visible=nasaOn();trueL.visible=nasaOn();
  (radioOn?eyeP:eyeR).forEach(l=>l.visible=false);beam.visible=!w.q&&hearing(t);if(beam.visible){const G=beam.geometry.attributes.position;G.setXYZ(0,0,0,0);G.setXYZ(1,w.mean.x,w.mean.y,w.mean.z);G.needsUpdate=true}
  eye.forEach((l,k)=>{const now=w.p.photo?w.p.k-1:w.p.k;l.visible=k<=now;const A=seg[k];l.geometry.setDrawRange(0,k<now?A.length:k===now?(w.p.photo?A.length:near(A,t)+2):0);l.material.opacity=k===now?1:.55});
  const px=v=>v*2*Math.tan(cam.fov*Math.PI/360)/r.height;[dN,dE].forEach(s=>s.scale.setScalar(px(s.userData.px)));
  if(lE){[lE,lM].forEach(l=>l.scale.set(px(142),px(20),1));lE.position.copy(earth.position);lM.position.copy(moon.position);const off=(l,rad)=>{const dd=cam.position.distanceTo(l.position),pr=rad/(dd*Math.tan(cam.fov*Math.PI/360))*r.height/2;l.center.set(-(pr+8)/142,.5)};off(lE,6.4);off(lM,1.75)}
  sight.visible=!!w.q;if(w.q){const b=S[w.p.k].b==="moon"?mv(t):new V;const G=sight.geometry.attributes.position;G.setXYZ(0,w.mean.x,w.mean.y,w.mean.z);G.setXYZ(1,b.x,b.y,b.z);G.needsUpdate=true}
  re.setScissorTest(false);re.setViewport(0,0,r.width,r.height);re.setClearColor(0x06080c,1);re.clear();cm.size=2.2;re.render(sc,cam);
  const box=$("#close").getBoundingClientRect();if(box.width&&box.bottom>0){ // close-up: same scene, centred on the estimate
    const sp=Math.max(tr.distanceTo(w.mean)*1.5,Math.hypot(...L)*1.7,.12),cc=closeCam,cp=pos.clone().sub(view.look).normalize();cc.up.copy(n0);cc.position.copy(w.mean).addScaledVector(cp,sp*8);cc.lookAt(w.mean);const as=box.width/box.height;cc.left=-sp*as;cc.right=sp*as;cc.bottom=-sp;cc.top=sp;cc.near=.01;cc.far=sp*16;cc.updateProjectionMatrix();
    const x=box.left-r.left,y=r.bottom-box.bottom;re.setViewport(x,y,box.width,box.height);re.setScissor(x,y,box.width,box.height);re.setScissorTest(true);re.setClearColor(0x0a0d13,1);re.clear();[dN,dE].forEach(s=>s.scale.setScalar(2*sp*9/box.height));sight.visible=false;if(lE)lE.visible=lM.visible=false;re.render(sc,cc);if(lE)lE.visible=lM.visible=true;re.setScissorTest(false);$("#scale").textContent=`${nf(2*sp*as/K)} km wide`}
}
const closeCam=new THREE.OrthographicCamera(-1,1,1,-1,.1,100);

/* words */
let said="";const put=(el,s)=>{if(el.textContent!==s)el.textContent=s};
function words(w){
  const m=w.p.photo?null:missAt(w.t),e=Math.hypot(...w.L)/K;
  put($("#miss"),w.p.photo?(w.p.k===0&&w.i<3?"Could be anywhere":`Fixing position`):`Off by ${nf(m)} km`);
  put($("#when"),w.p.photo?`${day(w.t)} UTC. Photo ${w.i+1} of ${byS[w.p.k].length}`:`${day(w.t)} UTC. It expected about ${nf(e)} km`);
  if(mine)return;const k=w.p.k;let s;
  if(!w.q&&hearing(w.t))s="The Dwingeloo telescope in the Netherlands hears the capsule. Its radio pitch shows changes in speed as small as 0.1 m/s.";
  else if(!w.q){const nx=k+1<S.length?Math.round((S[k+1].a-w.t)/3600):0;s=k+1<S.length?`No photos now. Coasting on gravity alone. Next photos in ${nx<1?"under an hour":nx+" hour"+(nx===1?"":"s")}.`:"Last photos taken. Coasting home to Earth."}
  else if(w.q.kind==="stars")s=`Long exposure. ${w.q.n} stars match the chart, so it knows which way it is looking.${k===1||k===3?" The second blob is a reflection in the lens.":""}`;
  else s=`${name(k)[0].toUpperCase()+name(k).slice(1)} is ${nf(w.q.rpx*2)} pixels wide, so it is ${nf(w.q.d)} km away. NASA says ${nf(w.q.true)}.`;put($("#cap"),s)}
/* measure it yourself */
const pic=$("#pic"),diskOf=k=>byS[k].filter(q=>q.kind==="disk").slice(-1)[0];let shown=null,vw=null,grab=null;
function fitDist(){const q=fitK;return q.d*q.rpx/mine.r}
function sayFit(){const a=fitDist(),q=fitK;$("#fitsay").textContent=`${nf(a)} km away. You are off by ${nf(Math.abs(a-q.true))} km, the filter by ${nf(Math.abs(q.d-q.true))}.`}
$("#fit").onclick=()=>{if(mine){mine=null;$("#fit").textContent="Measure it yourself";$("#fitsay").textContent="";play(true);return}const w=where(clock);fitK=w.q&&w.q.kind==="disk"?w.q:diskOf(w.p.k);mine={x:fitK.cen[0]+fitK.rpx*.22,y:fitK.cen[1]-fitK.rpx*.16,r:fitK.rpx*1.13};play(false);$("#fit").textContent="Done";put($("#cap"),"Drag the circle onto the edge of the disk. Drag the dot to resize it. Arrow keys nudge, + and - resize.");sayFit();dirty=true};
const ptIn=e=>{const r=pic.getBoundingClientRect(),d=pic.width/r.width;return [vw.x+(e.clientX-r.left)*d/vw.s,vw.y+(e.clientY-r.top)*d/vw.s]};
pic.style.touchAction="none";pic.addEventListener("pointerdown",e=>{if(!mine)return;const [x,y]=ptIn(e),hx=mine.x+mine.r*.7071,hy=mine.y+mine.r*.7071;grab=Math.hypot(x-hx,y-hy)<mine.r*.22?"r":[x-mine.x,y-mine.y];pic.setPointerCapture(e.pointerId)});
pic.addEventListener("pointermove",e=>{if(!mine||!grab)return;const [x,y]=ptIn(e);if(grab==="r")mine.r=clamp(Math.hypot(x-mine.x,y-mine.y),20,900);else{mine.x=x-grab[0];mine.y=y-grab[1]}sayFit();dirty=true});pic.addEventListener("pointerup",()=>grab=null);
addEventListener("keydown",e=>{if(!mine)return;const s=e.shiftKey?2:.25,k={ArrowLeft:["x",-s],ArrowRight:["x",s],ArrowUp:["y",-s],ArrowDown:["y",s],"+":["r",s],"=":["r",s],"-":["r",-s]}[e.key];if(k){mine[k[0]]+=k[1];sayFit();dirty=true;e.preventDefault()}});
function photo(w){const q=mine?fitK:w.q||shown||byS[w.p.k][byS[w.p.k].length-1];if(!mine)shown=w.q||byS[w.p.k][byS[w.p.k].length-1];const f=w.q&&!mine?w.f:1;vw=Photo.draw(pic,shown===q||mine?q:q,mine?1:q.kind==="disk"?f*2.6:0,q.kind==="disk"?(f-.35)*3:f*1.7,mine);pic.style.opacity=w.q||mine?1:.5;pic.style.cursor=mine?"move":"default"}
/* timeline: how far off, on a log scale */
const ln=$("#line");let base=null,bw=0;const LX=t=>ln.width*(.021+.955*(t/D.end)),lo=1,hi=5,LY=v=>{const h=ln.height;return h-24*bw-(clamp(Math.log10(Math.max(v,1)),lo,hi)-lo)/(hi-lo)*(h-46*bw)};
function strip(w){const r=ln.getBoundingClientRect(),d=Math.min(devicePixelRatio||1,2),W=Math.round(r.width*d),H=Math.round(r.height*d);bw=d;if(ln.width!==W||ln.height!==H||!base){ln.width=W;ln.height=H;base=document.createElement("canvas");base.width=W;base.height=H;const g=base.getContext("2d");g.font=`${14*d}px Atkinson, sans-serif`;
    [[100,"100 km"],[10000,"10,000 km"]].forEach(([v,s])=>{g.strokeStyle="rgba(238,240,242,.12)";g.beginPath();g.moveTo(0,LY(v));g.lineTo(W,LY(v));g.stroke();g.fillStyle="#a9b1ba";g.textAlign="right";g.fillText(s,W-8*d,LY(v)-5*d)});g.textAlign="left";if(radioOn)D.passes.forEach(([a,b])=>{g.fillStyle="rgba(155,226,143,.16)";g.fillRect(LX(a),18*d,LX(b)-LX(a),H-42*d);g.fillStyle="#9be28f";g.fillRect(LX(a),18*d,LX(b)-LX(a),3*d)});
    S.forEach((s,k)=>{g.fillStyle="rgba(255,255,255,.75)";g.fillRect(LX(s.a)-1*d,18*d,2.5*d,H-42*d)});
    for(let i=0;i<9;i++){const t=Date.UTC(2026,3,4+i)/1e3-D.t0;if(t<D.end){g.fillStyle="#a9b1ba";g.fillText(`April ${4+i}`,LX(t)+4*d,H-7*d);g.fillRect(LX(t),H-20*d,d,16*d)}}
    seg.forEach(A=>{g.fillStyle="rgba(255,179,71,.2)";g.beginPath();g.moveTo(LX(A[0][0]),LY(1));A.forEach(q=>g.lineTo(LX(q[0]),LY(Math.hypot(...q.slice(5,14)))));g.lineTo(LX(A[A.length-1][0]),LY(1));g.fill();g.strokeStyle="#ffb347";g.lineWidth=2.2*d;g.beginPath();A.forEach((q,i)=>i?g.lineTo(LX(q[0]),LY(q[14])):g.moveTo(LX(q[0]),LY(q[14])));g.stroke()});
    g.fillStyle="#ffb347";g.fillText("Real miss",LX(0)+12*d,14*d);const a=g.measureText("Real miss").width;g.fillStyle="rgba(255,179,71,.65)";g.fillText("Shaded: what it expected",LX(0)+a+28*d,14*d);const b=g.measureText("Shaded: what it expected").width;g.fillStyle="#fff";g.fillText("White bars: photos",LX(0)+a+b+48*d,14*d);if(radioOn){const c=g.measureText("White bars: photos").width;g.fillStyle="#9be28f";g.fillText("Green: radio telescope listening",LX(0)+a+b+c+68*d,14*d)}}
  const g=ln.getContext("2d");g.clearRect(0,0,ln.width,ln.height);g.drawImage(base,0,0);g.fillStyle="#fff";const x=LX(w.t);g.fillRect(x-d,16*d,2*d,ln.height-36*d);g.beginPath();g.arc(x,16*d,5*d,0,7);g.fill()}
const seekT=t=>{const p=plan.find(p=>t<=p.b)||plan[plan.length-1];clock=clamp(p.s+(t-p.a)/((p.b-p.a)||1)*(p.e-p.s),0,TOTAL-.01);dirty=true};
let dl=false;const lp=e=>{const r=ln.getBoundingClientRect();if(mine)$("#fit").click();seekT(clamp(((e.clientX-r.left)/r.width-.021)/.955,0,1)*D.end)};ln.addEventListener("pointerdown",e=>{dl=true;ln.setPointerCapture(e.pointerId);lp(e)});ln.addEventListener("pointermove",e=>dl&&lp(e));ln.addEventListener("pointerup",()=>dl=false);
/* controls */
function play(v){playing=v;$("#play").textContent=v?"Pause":"Play"}$("#play").onclick=()=>{if(mine)$("#fit").click();else{if(!playing&&clock>=TOTAL-.05)clock=0;play(!playing)}};
$("#jump").innerHTML=S.map((s,k)=>`<button data-k="${k}">${day(s.a).split(",")[0].replace("April","Apr")}${k===5?" pm":k===4?" am":""}</button>`).join("");$("#jump").onclick=e=>{const k=e.target.dataset.k;if(k==null)return;if(mine)$("#fit").click();clock=plan[2*k].s;play(true)};
$("#view").onchange=e=>{mode=e.target.value;if(mode==="moon"&&!mine)seekT(S[2].z+64000);view.zoom=1;dirty=true};$("#radio").onchange=e=>{radioOn=e.target.checked;seg=radioOn?segR:segP;eye=radioOn?eyeR:eyeP;base=null;dirty=true};if(new URLSearchParams(location.search).has("radio")){$("#radio").checked=true;$("#radio").onchange({target:$("#radio")})}$("#nasa").onchange=()=>dirty=true;addEventListener("resize",()=>{base=null;dirty=true});
const q0=new URLSearchParams(location.search);if(q0.has("t")){clock=clamp(+q0.get("t"),0,TOTAL-.01);play(false)}if(q0.get("view")){mode=q0.get("view");$("#view").value=mode}
D.photos.forEach((p,i)=>setTimeout(()=>Photo.img(p.i),i*60));
let last=performance.now();function tick(now){const dt=Math.min(.1,(now-last)/1e3);last=now;if(playing){clock+=dt;if(clock>=TOTAL-.02){clock=TOTAL-.02;play(false)}}const w=where(clock);if(scrollY<innerHeight){draw3(w);photo(w);strip(w)}words(w);document.querySelectorAll("#jump button").forEach((b,k)=>b.setAttribute("aria-pressed",k===w.p.k));requestAnimationFrame(tick)}
window.APP={where,plan,seek:c=>{clock=c},get clock(){return clock},play,view};
/* below the fold */
const F=D.score.filter,row=(k,t)=>F.find(f=>f.session===k&&f.kind===t);
$("#tab tbody").innerHTML=S.map((s,k)=>{const f=row(k,"session"),q=diskOf(k),c=D.score.coast[k];return `<tr><td>${day(s.a)}${k===0?" (practice)":""}</td><td>${name(k)}</td><td>${nf(q.true)} km</td><td>${nf(f.miss)} km</td><td>${nf(f.sigma)} km</td><td>${k?nf(c)+" km":""}</td><td>${nf(D.radio.ends[k])} km</td></tr>`}).join("");
const fb=D.score.flyby[0];$("#facts").innerHTML=`<li><b>Calling the pass behind the Moon.</b> On April 6, 22 hours ahead, it predicted a closest height of ${nf(fb.h)} km. NASA's path says ${nf(fb.h_true)}. It was ${Math.round(Math.abs(fb.t-fb.t_true))} seconds out.</li><li><b>Knowing which world it sees.</b> I told it only that the first session showed Earth. After that it tries both and keeps the one gravity allows. It was right all five times.</li><li><b>A 35 mm lens.</b> No lens data was given. 2,786 star sightings show the focal length is 34.98 mm.</li>`;
document.querySelectorAll("[data-shot]").forEach(c=>{const q=D.photos.find(p=>p.i==c.dataset.shot);Photo.draw(c,q,c.dataset.zoom?1:0,1,null)});
{const c=$("#grav"),d=2;c.width=720;c.height=569;const g=c.getContext("2d"),X=v=>[v.dot(xAx),v.dot(yAx)],P=D.true.map(pt).map(X),x0=-60,s=c.width/500,tx=p=>[(p[0]-x0)*s+10,c.height/2+30-p[1]*s];g.strokeStyle="#ffb347";g.lineWidth=2.5;g.beginPath();P.forEach((p,i)=>i?g.lineTo(...tx(p)):g.moveTo(...tx(p)));g.stroke();g.fillStyle="#7cc7ff";g.beginPath();g.arc(...tx([0,0]),9,0,7);g.fill();g.fillStyle="#cfd4da";g.beginPath();g.arc(...tx(X(mv(277000))),6,0,7);g.fill();g.font="22px Atkinson, sans-serif";g.fillText("Earth",tx([0,0])[0]-24,tx([0,0])[1]+38);const mm=tx(X(mv(277000)));g.fillText("Moon",mm[0]-60,mm[1]+36);S.forEach(s=>{const p=tx(X(at3(D.true,(s.a+s.z)/2)));g.fillStyle="#fff";g.beginPath();g.arc(...p,6,0,7);g.fill()});g.fillStyle="#a9b1ba";g.fillText("White dots: photo sessions",16,32)}
requestAnimationFrame(tick);
})();
