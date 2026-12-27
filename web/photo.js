// The photo panel: draws a real photo, the stars it matched, the edge it found, and lets you measure the disk yourself.
const Photo=(()=>{
  const cache={},EYE="#ffb347";
  const img=i=>cache[i]||(cache[i]=Object.assign(new Image(),{src:`photos/${i}.jpg`}));
  const clamp=(v,a,b)=>Math.min(b,Math.max(a,v)),ease=t=>t<0?0:t>1?1:t*t*(3-2*t);
  function size(c){const r=c.getBoundingClientRect(),d=Math.min(devicePixelRatio||1,2),w=Math.round(r.width*d),h=Math.round(r.height*d);if(c.width!==w||c.height!==h){c.width=w;c.height=h}return d}
  // zoom: 0 whole photo, 1 close on the disk
  function draw(c,q,zoom,show,mine){
    const d=size(c),g=c.getContext("2d"),im=img(q.i),W=c.width,H=c.height;g.fillStyle="#000";g.fillRect(0,0,W,H);
    let vw=2592,x=0,y=0;if(q.kind==="disk"){const z=ease(zoom),w=Math.max(q.rpx*3.1,300);vw=2592*(1-z)+w*1.265*z;const vh=vw*2048/2592;x=(1296-vw/2)*(1-z)+(q.cen[0]-vw/2)*z;y=(1024-vh/2)*(1-z)+(q.cen[1]-vh/2)*z}
    const s=W/vw,X=v=>(v-x)*s,Y=v=>(v-y)*s;if(!im.complete||!im.naturalWidth){im.onload=()=>draw(c,q,zoom,show,mine);return {s,x,y}}
    g.imageSmoothingEnabled=s<3;g.drawImage(im,X(0),Y(0),2592*s,2048*s);g.lineWidth=1.5*d;g.font=`${15*d}px Atkinson, sans-serif`;
    if(q.kind==="stars"&&show>0){const n=Math.ceil(q.stars.length*Math.min(1,show));const put=[];q.stars.slice(0,n).forEach(([a,b,name,m])=>{g.strokeStyle=EYE;g.beginPath();g.arc(X(a),Y(b),(m<3?11:7)*d,0,7);g.stroke();if(put.length<7&&!name.startsWith("HIP")&&!/^[A-Z][A-Za-z]{2}$/.test(name)&&put.every(([u,v])=>Math.abs(v-Y(b))>20*d||Math.abs(u-X(a))>150*d)){put.push([X(a),Y(b)]);const t=nice(name),w=g.measureText(t).width,lx=X(a)+(X(a)+w+16*d>W?-w-14*d:14*d),ly=clamp(Y(b)+5*d,16*d,H-6*d);g.save();g.strokeStyle="#000a";g.lineWidth=4*d;g.lineJoin="round";g.strokeText(t,lx,ly);g.restore();g.fillStyle="#ffe2b8";g.fillText(t,lx,ly)}})}
    if(q.kind==="disk"&&!mine&&show>0){g.strokeStyle=EYE;const n=Math.round(q.ring.length*Math.min(1,show));g.beginPath();q.ring.slice(0,n+1).forEach(([a,b],k)=>k?g.lineTo(X(a),Y(b)):g.moveTo(X(a),Y(b)));if(show>=1)g.closePath();g.setLineDash([5*d,5*d]);g.stroke();g.setLineDash([]);g.fillStyle="#fff";if(show>.5)q.edge.forEach(([a,b])=>{g.beginPath();g.arc(X(a),Y(b),1.9*d,0,7);g.fill()})}
    if(mine){g.strokeStyle=EYE;g.beginPath();g.arc(X(mine.x),Y(mine.y),mine.r*s,0,7);g.stroke();g.fillStyle=EYE;g.beginPath();g.arc(X(mine.x+mine.r*.7071),Y(mine.y+mine.r*.7071),7*d,0,7);g.fill();g.beginPath();g.moveTo(X(mine.x)-8*d,Y(mine.y));g.lineTo(X(mine.x)+8*d,Y(mine.y));g.moveTo(X(mine.x),Y(mine.y)-8*d);g.lineTo(X(mine.x),Y(mine.y)+8*d);g.stroke()}
    return {s,x,y}
  }
  const GREEK={Alp:"α",Bet:"β",Gam:"γ",Del:"δ",Eps:"ε",Zet:"ζ",Eta:"η",The:"θ",Iot:"ι",Kap:"κ",Lam:"λ",Mu:"μ",Nu:"ν",Xi:"ξ",Omi:"ο",Pi:"π",Rho:"ρ",Sig:"σ",Tau:"τ",Ups:"υ",Phi:"φ",Chi:"χ",Psi:"ψ",Ome:"ω"};
  const nice=n=>n.replace(/^([A-Z][a-z]{1,2})(-?\d*) (\w+)$/,(m,a,b,c)=>GREEK[a]?GREEK[a]+b.replace("-","")+" "+c:m);
  return {draw,img,nice}
})();
