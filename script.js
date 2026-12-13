
(function(){
"use strict";
/* ================= вектор амалдары ================= */
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const mul=(a,k)=>[a[0]*k,a[1]*k,a[2]*k];
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const len=a=>Math.sqrt(dot(a,a));
const unit=a=>{const l=len(a)||1;return mul(a,1/l)};
const cent=ps=>mul(ps.reduce(add,[0,0,0]),1/ps.length);
const PI=Math.PI, rad=d=>d*PI/180;
const fmt=(x,d=2)=>{const r=Number(x.toFixed(d));return (Object.is(r,-0)?0:r).toString().replace('.',',')};
const vstr=v=>'('+v.map(x=>fmt(x)).join('; ')+')';

/* ================= геометрия ================= */
function normR(vs,R){const m=Math.max(...vs.map(len));return vs.map(v=>mul(v,R/m))}
function deltaFaces(vs){
  let md=Infinity;
  for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++)md=Math.min(md,len(sub(vs[i],vs[j])));
  const adj=(i,j)=>len(sub(vs[i],vs[j]))<md*1.01,f=[];
  for(let i=0;i<vs.length;i++)for(let j=i+1;j<vs.length;j++)if(adj(i,j))
    for(let k=j+1;k<vs.length;k++)if(adj(i,k)&&adj(j,k))f.push([i,j,k]);
  return f;
}
function sortAround(center,pts){ // center-ге перпендикуляр жазықтықта бұрыш бойынша реттеу
  const n=unit(center),p0=pts[0],u=unit(sub(p0,mul(n,dot(p0,n)))),w=cross(n,u);
  return pts.slice().sort((a,b)=>Math.atan2(dot(a,w),dot(a,u))-Math.atan2(dot(b,w),dot(b,u)));
}
const PHI=(1+Math.sqrt(5))/2;
function icosa(){const v=[];[-1,1].forEach(a=>[-1,1].forEach(b=>{v.push([0,a,b*PHI]);v.push([a,b*PHI,0]);v.push([b*PHI,0,a]);}));return {v,f:deltaFaces(v)}}
function solid(name){
  let v,f;
  if(name==='cube'){v=[];for(let i=0;i<8;i++)v.push([i&1?1:-1,i&2?1:-1,i&4?1:-1]);
    f=[[0,1,3,2],[4,5,7,6],[0,1,5,4],[2,3,7,6],[0,2,6,4],[1,3,7,5]];}
  else if(name==='octa'){v=[[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]];f=deltaFaces(v);}
  else{const I=icosa();v=I.v;f=I.f;
    if(name==='dodeca'){const c=f.map(t=>cent(t.map(i=>v[i])));
      f=v.map((vv,vi)=>{const ids=[];f.forEach((t,fi)=>{if(t.includes(vi))ids.push(fi)});
        const pts=sortAround(vv,ids.map(i=>c[i]));return pts.map(p=>c.indexOf(p));});v=c;}}
  v=normR(v,1.7);
  return f.map(t=>t.map(i=>v[i]));
}
// дұрыс пирамида және оның жазбасы (t: 0 — жабық, 1 — жазық)
function pyramidNet(n,R,h,yb,t,rot){
  const C=[0,yb,0],up=[0,1,0],base=[];
  for(let k=0;k<n;k++){const a=rot+2*PI*k/n;base.push([R*Math.cos(a),yb,R*Math.sin(a)]);}
  const faces=[base.slice()];
  for(let k=0;k<n;k++){const A=base[k],B=base[(k+1)%n],Mm=mul(add(A,B),.5),rin=len(sub(Mm,C)),u=unit(sub(Mm,C)),s=Math.hypot(h,rin);
    const ph=(1-t)*(PI-Math.atan2(h,rin));
    faces.push([A,B,add(Mm,add(mul(u,s*Math.cos(ph)),mul(up,s*Math.sin(ph))))]);}
  return faces;
}
function cubeNet(t){
  const a=2,yb=-1,up=[0,1,0],ph=(1-t)*PI/2;
  const b=[[-1,yb,-1],[1,yb,-1],[1,yb,1],[-1,yb,1]],faces=[b.slice()];
  for(let k=0;k<4;k++){const A=b[k],B=b[(k+1)%4],u=unit(sub(mul(add(A,B),.5),[0,yb,0]));
    const d1=add(mul(u,Math.cos(ph)),mul(up,Math.sin(ph))),A2=add(A,mul(d1,a)),B2=add(B,mul(d1,a));
    faces.push([A,B,B2,A2]);
    if(k===2){const d2=add(mul(u,Math.cos(2*ph)),mul(up,Math.sin(2*ph)));faces.push([A2,B2,add(B2,mul(d2,a)),add(A2,mul(d2,a))]);}}
  return faces;
}
function truncIcosa(){
  const {v,f}=icosa(),nb=v.map(()=>new Set());
  f.forEach(([a,b,c])=>{nb[a].add(b).add(c);nb[b].add(a).add(c);nb[c].add(a).add(b);});
  const p=(i,j)=>add(v[i],mul(sub(v[j],v[i]),1/3)),out=[];
  v.forEach((vv,i)=>out.push({p:sortAround(vv,[...nb[i]].map(j=>p(i,j))),pent:true}));
  f.forEach(([a,b,c])=>out.push({p:[p(a,b),p(b,a),p(b,c),p(c,b),p(c,a),p(a,c)],pent:false}));
  const k=1.75/len(out[0].p[0]);
  return out.map(o=>({p:o.p.map(q=>mul(q,k)),pent:o.pent}));
}
function dualLines(faces,color){
  const c=faces.map(cent),same=(a,b)=>len(sub(a,b))<1e-6,out=[];
  for(let i=0;i<faces.length;i++)for(let j=i+1;j<faces.length;j++){
    let n=0;faces[i].forEach(a=>{if(faces[j].some(b=>same(a,b)))n++});
    if(n>=2)out.push(line(c[i],c[j],color,2.4));}
  return out;
}
// айналу беті: profile=[[r,h],...]
function lathe(profile,segs,axis,color,alpha,stroke,closed,angMax,o){
  const full=angMax==null||angMax>=2*PI-1e-6,A=full?2*PI:angMax,cnt=full?segs:segs+1;
  const ring=([r,h])=>{const out=[];for(let s=0;s<cnt;s++){const t=A*s/segs,c=r*Math.cos(t),sn=r*Math.sin(t);out.push(axis==='x'?[h,c,sn]:[c,h,sn]);}return out};
  const Rg=profile.map(ring),items=[],n=closed?Rg.length:Rg.length-1;
  for(let i=0;i<n;i++){const P1=Rg[i],P2=Rg[(i+1)%Rg.length];
    for(let s=0;s<segs;s++){const s2=full?(s+1)%segs:s+1;
      items.push({t:'poly',p:[P1[s],P1[s2],P2[s2],P2[s]],c:color,a:alpha,s:stroke,o});}}
  return items;
}
const arrow=(a,b,c,label,w)=>({t:'arrow',a,b,c,label,w:w||2.8});
const line=(a,b,c,w,dash)=>({t:'line',a,b,c,w:w||1,dash});
const label=(p,text,c)=>({t:'label',p,text,c});
function mapItems(items,fn){return items.map(it=>it.t==='poly'?Object.assign({},it,{p:it.p.map(fn)}):it.t==='label'?Object.assign({},it,{p:fn(it.p)}):Object.assign({},it,{a:fn(it.a),b:fn(it.b)}))}

/* ================= І зал ================= */
const EDGE='rgba(190,190,255,.65)';
function polyBuild(kind,color,P){
  let faces;
  const net=P.net||0;
  if(kind==='tetra'){const e=2.9;faces=pyramidNet(3,e/Math.sqrt(3),e*Math.sqrt(2/3),-e*Math.sqrt(2/3)/4,net,PI/6);}
  else if(kind==='cube')faces=net>0?cubeNet(net):solid('cube');
  else faces=solid(kind);
  const glass=P.glass||P.dual;
  const it=faces.map(p=>({t:'poly',p,c:color,a:glass?.32:1,s:'edge'}));
  if(P.dual&&net===0)it.push(...dualLines(faces,'#d62839'));
  return it;
}

/* ================= ІІ зал ================= */
function revBody(profile,closed,sw,color){
  const ang=rad(sw),it=[];
  if(ang>.01)it.push(...lathe(profile,Math.max(3,Math.round(48*ang/(2*PI))),'y',color,1,'mesh',closed,ang));
  if(sw<360){
    const sec=a=>({t:'poly',p:profile.map(([r,h])=>[r*Math.cos(a),h,r*Math.sin(a)]),c:'#f9c74f',a:.95,s:'edge'});
    it.push(sec(0));if(ang>.01)it.push(sec(ang));
  }
  it.push(line([0,-2.2,0],[0,2.2,0],'rgba(43,45,66,.55)',1.3,true));
  return it;
}
const SW={k:'sw',label:'Айналдыру',min:0,max:360,step:5,val:360,anim:true,f:v=>Math.round(v)+'°'};
function pisa(P){
  const it=[],col='#f3ead7',ring='#d8c9a3';let y=-1.65;
  const cyl=(r,h,c)=>{it.push(...lathe([[0,y],[r,y],[r,y+h],[0,y+h]],32,'y',c,1,'mesh'));y+=h;};
  cyl(.58,.45,col);
  for(let k=0;k<6;k++){const y0=y;cyl(.48,.36,col);
    for(let s=0;s<20;s++){const t=2*PI*s/20;it.push(line([.6*Math.cos(t),y0,.6*Math.sin(t)],[.6*Math.cos(t),y0+.36,.6*Math.sin(t)],'#b9a67a',1.7));}
    it.push(...lathe([[0,y],[.64,y],[.64,y+.05],[0,y+.05]],32,'y',ring,1,'mesh'));y+=.05;}
  cyl(.36,.32,col);
  it.push(...lathe([[.36,y],[.28,y+.08],[0,y+.11]],24,'y',ring,1,'mesh'));
  const top=y+.11,H=top+1.65,th=rad(P.tilt),c=Math.cos(th),s=Math.sin(th);
  const T=mapItems(it,p=>{const yy=p[1]+1.65;return[p[0]*c+yy*s,-p[0]*s+yy*c-1.65,p[2]]});
  const ground=lathe([[0,-1.66],[1.5,-1.66]],36,'y','#a7c957',1,'mesh');
  const tx=H*s,ty=H*c-1.65;
  return ground.concat(T,[line([tx,ty,0],[tx,-1.64,0],'#d62839',1.6,true),arrow([0,-1.62,0],[tx,-1.62,0],'#d62839','d',2.4)]);
}
function yurt(P){
  const it=[],R=1.6,yb=-1,wall=Math.min(1,P.asm*2),H=1.1*wall;
  it.push(...lathe([[0,yb-.01],[2.4,yb-.01]],40,'y','#b7e4c7',1,'mesh'));
  it.push(...lathe([[0,yb],[R,yb]],40,'y','#d4a373',1,'mesh'));
  if(H>.01){
    it.push(...lathe([[R,yb],[R,yb+H]],40,'y','#fbf6ec',1,'mesh'));
    for(let s=0;s<28;s++){const a=2*PI*s/28,b=a+.35;
      it.push(line([R*1.005*Math.cos(a),yb,R*1.005*Math.sin(a)],[R*1.005*Math.cos(b),yb+H,R*1.005*Math.sin(b)],'rgba(160,110,60,.35)',1));}
  }
  if(wall>=1){
    it.push(...lathe([[R+.012,yb+H-.17],[R+.012,yb+H]],40,'y','#c1121f',1,'mesh'));
    const a1=PI/2-.2,a2=PI/2+.2,r=R+.02;
    it.push({t:'poly',p:[[r*Math.cos(a1),yb,r*Math.sin(a1)],[r*Math.cos(a2),yb,r*Math.sin(a2)],[r*Math.cos(a2),yb+.78,r*Math.sin(a2)],[r*Math.cos(a1),yb+.78,r*Math.sin(a1)]],c:'#9c4a1a',a:1,s:'edge'});
  }
  if(P.asm>.5){
    const rp=Math.min(1,(P.asm-.5)*2),off=(1-rp)*1.9,y0=yb+1.1+off,pr=[];
    for(let i=0;i<=8;i++){const s=i/8;pr.push([R-(R-.36)*s,y0+.85*Math.sin(s*PI/2)]);}
    it.push(...lathe(pr,40,'y','#efe3c8',1,'mesh'));
    const yt=y0+.85,ring=[];for(let i=0;i<12;i++){const t=2*PI*i/12;ring.push([.36+.05*Math.cos(t),yt+.05*Math.sin(t)]);}
    it.push(...lathe(ring,28,'y','#8d5524',1,'mesh',true));
    [[[-.36,0],[.36,0]],[[0,-.36],[0,.36]]].forEach(([a,b])=>{const m=[(a[0]+b[0])/2,yt+.14,(a[1]+b[1])/2];
      it.push(line([a[0],yt,a[1]],m,'#8d5524',3));it.push(line(m,[b[0],yt,b[1]],'#8d5524',3));});
  }
  return it;
}
function bayterek(P){
  const it=[];
  it.push(...lathe([[0,-1.82],[1.7,-1.82]],40,'y','#dfe6ea',1,'mesh','axis'));
  it.push(...lathe([[0,-1.8],[.7,-1.8],[.7,-1.68],[0,-1.68]],36,'y','#b0bec5',1,'mesh',false,null,'axis'));
  it.push(...lathe([[.22,-1.68],[.2,-.6],[.15,.3],[.12,.8]],28,'y','#f4f6f8',1,'mesh',false,null,'axis'));
  for(let k=0;k<22;k++){const th=2*PI*k/22;
    [1,-1].forEach(sg=>{let prev=null;for(let j=0;j<=7;j++){const s=j/7,r=.12+.62*Math.sin(s*PI/2),a=th+sg*s*.7,p=[r*Math.cos(a),.75+.85*s,r*Math.sin(a)];
      if(prev)it.push(line(prev,p,'#7b8a97',1.4));prev=p;}});}
  const pr=[];for(let i=0;i<=20;i++){const t=-PI/2+PI*i/20;pr.push([.43*Math.cos(t),1.46+.43*Math.sin(t)]);}
  it.push(...lathe(pr,36,'y','#f2b705',1,'mesh',false,null,[0,1.46,0]));
  return it;
}

/* ================= ІІІ зал ================= */
const M=v=>[v[0],v[2],-v[1]];
const AX={x:'#e63946',y:'#2a9d8f',z:'#4361ee'};
function grid(L,withZ){
  const it=[];
  for(let i=-L;i<=L;i++){it.push(line(M([i,-L,0]),M([i,L,0]),'rgba(148,163,184,.25)',1));it.push(line(M([-L,i,0]),M([L,i,0]),'rgba(148,163,184,.25)',1));}
  it.push(arrow(M([-L-.4,0,0]),M([L+.7,0,0]),AX.x,'x',1.5));
  it.push(arrow(M([0,-L-.4,0]),M([0,L+.7,0]),AX.y,'y',1.5));
  if(withZ)it.push(arrow(M([0,0,-L-.4]),M([0,0,L+.7]),AX.z,'z',1.5));
  return it;
}
const VC={a:'#f08c00',b:'#0891b2',s:'#e11d48',p:'#d6336c',c:'#7c3aed'};
function vecScene(P,mode){
  const a=[P.a1,P.a2,P.a3],b=[P.b1,P.b2,P.b3],O=M([0,0,0]),it=grid(3,true),A=M(a),B=M(b);
  if(len(a)>1e-9)it.push(arrow(O,A,VC.a,'a'));
  if(len(b)>1e-9)it.push(arrow(O,B,VC.b,'b'));
  if(mode==='sum'){const C=M(add(a,b));
    it.push({t:'poly',p:[O,A,C,B],c:'#fda4af',a:.35,s:'none'});
    it.push(line(A,C,VC.b,1.4,true));it.push(line(B,C,VC.a,1.4,true));
    if(len(add(a,b))>1e-9)it.push(arrow(O,C,VC.s,'a+b',3.2));}
  if(mode==='dot'&&len(a)>1e-9){const p=mul(a,dot(a,b)/dot(a,a));
    it.push(line(B,M(p),'rgba(43,45,66,.6)',1.3,true));
    if(len(p)>1e-9)it.push(arrow(O,M(p),VC.p,'проекция',3.6));}
  if(mode==='cross'){const c=cross(a,b);
    it.push({t:'poly',p:[O,A,M(add(a,b)),B],c:'#c4b5fd',a:.45,s:'none'});
    if(len(c)>1e-9)it.push(arrow(O,M(c),VC.c,'a×b',3.2));}
  return it;
}
function vecLive(P,mode){
  const a=[P.a1,P.a2,P.a3],b=[P.b1,P.b2,P.b3];
  let s=`a = <b>${vstr(a)}</b>, |a| = <b>${fmt(len(a))}</b><br>b = <b>${vstr(b)}</b>, |b| = <b>${fmt(len(b))}</b><br>`;
  if(mode==='sum'){const c=add(a,b);s+=`a + b = <b>${vstr(c)}</b><br>|a + b| = <b>${fmt(len(c))}</b>`;}
  if(mode==='dot'){const d=dot(a,b),la=len(a),lb=len(b);s+=`a·b = <b>${fmt(d)}</b><br>`;
    if(la>0&&lb>0){const cs=Math.max(-1,Math.min(1,d/(la*lb)));s+=`cos φ = <b>${fmt(cs,3)}</b>, φ = <b>${fmt(Math.acos(cs)*180/PI,1)}°</b>`;}
    if(Math.abs(d)<1e-9&&la>0&&lb>0)s+='<br>🎯 Векторлар перпендикуляр!';}
  if(mode==='cross'){const c=cross(a,b);s+=`a × b = <b>${vstr(c)}</b><br>Параллелограмм ауданы S = |a × b| = <b>${fmt(len(c))}</b>`;}
  return s;
}
const dirOf=c=>[Math.sin(rad(c)),Math.cos(rad(c)),0];
function planeScene(P){
  const v=mul(dirOf(P.course),P.v/100),w=mul(dirOf(P.wdir),P.w/100),u=add(v,w),O=M([0,0,0]),it=grid(3,false);
  it.push(label(M([0,3.9,0]),'С (солтүстік)','#2b2d42'),label(M([3.9,0,0]),'Ш','#2b2d42'),label(M([0,-3.9,0]),'О','#2b2d42'),label(M([-3.9,0,0]),'Б','#2b2d42'));
  const f=dirOf(P.course),r=[f[1],-f[0],0];
  const sh=[[.45,0],[.08,.06],[.02,.44],[-.06,.44],[-.1,.06],[-.3,.05],[-.36,.18],[-.41,.18],[-.38,0]];
  const full=sh.concat(sh.slice(1,-1).reverse().map(([x,y])=>[x,-y]));
  it.push({t:'poly',p:full.map(([x,y])=>M(add(add(mul(f,x),mul(r,y)),[0,0,.03]))),c:'#3d5a80',a:1,s:'edge'});
  if(len(v)>1e-9)it.push(arrow(O,M(v),'#4361ee','v (ұшақ)',3));
  if(len(w)>1e-9)it.push(arrow(M(v),M(u),'#0891b2','w (жел)',2.6));
  if(len(u)>1e-9)it.push(arrow(O,M(u),'#e11d48','u = v + w',3.2));
  return it;
}
function planeLive(P){
  const v=mul(dirOf(P.course),P.v),w=mul(dirOf(P.wdir),P.w),u=add(v,w),lu=len(u);
  let crs=(Math.atan2(u[0],u[1])*180/PI+360)%360,drift=0;
  if(lu>0&&P.v>0){drift=Math.acos(Math.max(-1,Math.min(1,dot(u,v)/(lu*P.v))))*180/PI;}
  return `Жерге қатысты жылдамдық |u| = <b>${fmt(lu,1)} км/сағ</b><br>Нақты бағыты (курс): <b>${fmt(crs,1)}°</b><br>Желдің ығыстыру бұрышы: <b>${fmt(drift,1)}°</b>`;
}

/* ================= IV зал ================= */
function intScene(f,x0,x1,P,vert){
  const sh=-(x0+x1)/2,it=[],L0=x0+sh-.8,L1=x1+sh+.9;
  it.push(arrow([L0,0,0],[L1,0,0],AX.x,'x',1.5));
  const N=60;let prev=null;
  for(let i=0;i<=N;i++){const x=x0+(x1-x0)*i/N,p=[x+sh,f(x),0];if(prev)it.push(line(prev,p,'#d97706',2.8));prev=p;}
  if(P.surf){const prof=[];for(let i=0;i<=40;i++){const x=x0+(x1-x0)*i/40;prof.push([f(x),x+sh]);}
    it.push(...lathe(prof,36,'x','#fb923c',P.disc?.25:.95,P.disc?'none':'mesh'));}
  if(P.disc){const n=P.n,dx=(x1-x0)/n;
    for(let i=0;i<n;i++){const a=x0+i*dx,b=a+dx,r=f(a+dx/2);
      it.push(...lathe([[0,a+sh],[r,a+sh],[r,b+sh],[0,b+sh]],28,'x','#4cc9f0',.95,'disc'));}}
  return vert?mapItems(it,p=>[-p[1],p[0],p[2]]):it;
}
function intLive(f,x0,x1,P,exact,exactTxt,solved){
  const n=P.n,dx=(x1-x0)/n;let s=0;for(let i=0;i<n;i++){const r=f(x0+(i+.5)*dx);s+=PI*r*r*dx;}
  let h=`Дискілер саны: <b>${n}</b>, қалыңдығы Δx = <b>${fmt(dx,3)}</b><br>Жуық көлем: V ≈ π·Σ f(xᵢ)²·Δx = <b>${fmt(s,3)}</b>`;
  if(solved)h+=`<br>Нақты көлем: V = ${exactTxt} ≈ <b>${fmt(exact,3)}</b><br>Қателік: <b>${fmt(Math.abs(s-exact)/exact*100,2)}%</b>`;
  else h+='<br><span style="color:var(--muted)">Нақты мән тапсырманы шешкеннен кейін ашылады.</span>';
  return h;
}
const intP=[{k:'n',label:'Дискілер n',min:1,max:40,step:1,val:6,anim:true},{k:'disc',type:'check',label:'Дискілерді көрсету',val:true},{k:'surf',type:'check',label:'Айналу бетін көрсету',val:true}];

/* ================= иллюстрациялар ================= */
const sky=(a,b)=>`<defs><linearGradient id="g§" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="${a}"/><stop offset="1" stop-color="${b}"/></linearGradient></defs><rect width="160" height="100" fill="url(#g§)"/>`;
const SV=(inner)=>`<svg viewBox="0 0 160 100" preserveAspectRatio="xMidYMid slice" xmlns="http://www.w3.org/2000/svg">${inner}</svg>`;
function ballSvg(){
  const pg=(cx,cy,r,rot)=>Array.from({length:5},(_,k)=>{const a=rot+2*PI*k/5;return (cx+r*Math.cos(a)).toFixed(1)+','+(cy+r*Math.sin(a)).toFixed(1)}).join(' ');
  let s='',l='';
  s+=`<polygon points="${pg(80,50,11,-PI/2)}"/>`;
  for(let k=0;k<5;k++){const a=-PI/2+PI/5+2*PI*k/5,cx=80+32*Math.cos(a),cy=50+32*Math.sin(a);s+=`<polygon points="${pg(cx,cy,11,a+PI)}"/>`;
    const va=-PI/2+2*PI*k/5;l+=`M${(80+11*Math.cos(va)).toFixed(1)} ${(50+11*Math.sin(va)).toFixed(1)}L${(80+27*Math.cos(va)).toFixed(1)} ${(50+27*Math.sin(va)).toFixed(1)}`;}
  return SV(sky('#d8f3dc','#95d5b2')+`<defs><clipPath id="c§"><circle cx="80" cy="50" r="34"/></clipPath></defs><ellipse cx="86" cy="88" rx="30" ry="5" fill="#52b788" opacity=".6"/><circle cx="80" cy="50" r="34" fill="#fff"/><g clip-path="url(#c§)"><g fill="#2b2d42">${s}</g><path d="${l}" stroke="#2b2d42" stroke-width="1.2"/></g><circle cx="80" cy="50" r="34" fill="none" stroke="#2b2d42" stroke-width="2"/>`);
}
const ILL={
  pyramid:SV(sky('#ffcf99','#fff3e0')+`<circle cx="132" cy="22" r="10" fill="#ffb703"/><polygon points="104,80 126,50 150,80" fill="#e9b872"/><polygon points="126,50 150,80 138,82" fill="#c98f4e"/><rect y="79" width="160" height="21" fill="#f1c27d"/><polygon points="28,82 74,20 92,86" fill="#f4a261"/><polygon points="74,20 126,78 92,86" fill="#c9733f"/><path d="M42 66h40M52 52h28M62 38h16" stroke="#d98b52" stroke-width="1" opacity=".7"/>`),
  ball:ballSvg(),
  pisa:SV(sky('#bde0fe','#eef6ff')+`<rect y="86" width="160" height="14" fill="#a7c957"/><line x1="80" y1="10" x2="80" y2="88" stroke="#e63946" stroke-width="1" stroke-dasharray="3 2"/><g transform="rotate(6 80 88)"><rect x="67" y="22" width="26" height="66" fill="#f6efdf" stroke="#c4b48c"/><g stroke="#c4b48c"><path d="M64 32h32M64 42h32M64 52h32M64 62h32M64 72h32" stroke-width="2"/><path d="M71 22v60M75.5 22v60M80 22v60M84.5 22v60M89 22v60" stroke-width=".8" stroke-dasharray="7 3"/></g><rect x="70" y="12" width="20" height="10" fill="#efe4cc" stroke="#c4b48c"/><path d="M72 12 Q80 6 88 12" fill="#e6d7b6" stroke="#c4b48c"/></g>`),
  yurt:SV(sky('#caf0f8','#f1faee')+`<rect y="80" width="160" height="20" fill="#b7e4c7"/><path d="M38 57 C50 42 62 33 72 31 L88 31 C98 33 110 42 122 57 Z" fill="#efe3c8" stroke="#c9b27c"/><rect x="40" y="57" width="80" height="27" fill="#fbf6ec" stroke="#c9b27c"/><rect x="40" y="57" width="80" height="5" fill="#c1121f"/><path d="M40 62${' l5 -5 l5 5'.repeat(8)}" fill="none" stroke="#ffd166" stroke-width="1"/><rect x="72" y="66" width="16" height="18" fill="#9c4a1a"/><path d="M75 70h10M75 75h10M75 80h10" stroke="#ffd166" stroke-width="1"/><ellipse cx="80" cy="31" rx="8" ry="2.5" fill="#8d5524"/>`),
  bayterek:SV(sky('#a2d2ff','#e7f3ff')+`<defs><radialGradient id="s§" cx=".35" cy=".35"><stop offset="0" stop-color="#fff3b0"/><stop offset="1" stop-color="#e0a000"/></radialGradient></defs><rect y="88" width="160" height="12" fill="#cfd8dc"/><rect x="64" y="84" width="32" height="5" fill="#b0bec5"/><polygon points="76,85 84,85 82,44 78,44" fill="#fff" stroke="#90a4ae" stroke-width=".8"/><path d="M80 46Q66 38 62 24M80 46Q70 36 68 19M80 46Q76 34 74 17M80 46Q94 38 98 24M80 46Q90 36 92 19M80 46Q84 34 86 17" fill="none" stroke="#90a4ae" stroke-width="1.1"/><circle cx="80" cy="26" r="11" fill="url(#s§)"/>`),
  plane:SV(sky('#dbeafe','#f8fbff')+`<g fill="#fff"><ellipse cx="30" cy="22" rx="16" ry="6"/><ellipse cx="132" cy="80" rx="18" ry="6"/></g><line x1="80" y1="84" x2="80" y2="32" stroke="#4361ee" stroke-width="3"/><polygon points="80,24 75,34 85,34" fill="#4361ee"/><line x1="80" y1="30" x2="108" y2="30" stroke="#0891b2" stroke-width="2.5" stroke-dasharray="4 3"/><polygon points="116,30 106,25 106,35" fill="#0891b2"/><line x1="80" y1="84" x2="110.6" y2="38.4" stroke="#e11d48" stroke-width="3"/><polygon points="115,31 113.9,43.2 105.8,37.6" fill="#e11d48"/><g transform="translate(44 60)" fill="#3d5a80"><path d="M0 -13 L2 -4 L13 2 L13 4.5 L2 1.5 L1.5 8 L5 11 L5 12.5 L0 11 L-5 12.5 L-5 11 L-1.5 8 L-2 1.5 L-13 4.5 L-13 2 L-2 -4 Z"/></g><g font-family="Arial" font-size="10" font-weight="700"><text x="68" y="56" fill="#4361ee">v</text><text x="94" y="22" fill="#0891b2">w</text><text x="100" y="64" fill="#e11d48">u</text></g>`),
  barrel:SV(sky('#fef3e2','#fde2c0')+`<rect y="84" width="160" height="16" fill="#d4a373" opacity=".5"/><path d="M52 16 Q40 50 52 84 L108 84 Q120 50 108 16 Z" fill="#c98b4f" stroke="#7f5539" stroke-width="1.5"/><path d="M66 16 Q60 50 66 84M80 16V84M94 16 Q100 50 94 84" stroke="#a06a3b" fill="none"/><path d="M48 28 Q80 33 112 28M45 50 Q80 55 115 50M48 72 Q80 77 112 72" stroke="#5c3d2e" stroke-width="3" fill="none"/><ellipse cx="80" cy="16" rx="28" ry="4" fill="#b07444" stroke="#7f5539"/>`),
  tower:SV(sky('#e0e7ff','#f8fafc')+`<defs><clipPath id="c§"><path d="M48 88 Q78 52 62 14 L98 14 Q82 52 112 88 Z"/></clipPath></defs><rect y="86" width="160" height="14" fill="#cbd5e1"/><g fill="#fff"><circle cx="72" cy="10" r="8"/><circle cx="85" cy="6" r="9"/><circle cx="97" cy="11" r="7"/><circle cx="63" cy="14" r="6"/></g><path d="M48 88 Q78 52 62 14 L98 14 Q82 52 112 88 Z" fill="#dfe4ea" stroke="#94a3b8" stroke-width="1.2"/><g clip-path="url(#c§)" stroke="#aab4c0" stroke-width=".9"><path d="M40 92 100 6M55 92 110 10M70 92 118 22M120 92 60 6M105 92 50 10M90 92 42 22"/></g>`)
};
function ill(k){const u=Math.random().toString(36).slice(2,8);return ILL[k].replace(/§/g,u);}

/* ================= залдар мен экспонаттар ================= */
const IC={
  poly:'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linejoin="round"><path d="M12 2.5 20.5 7.3v9.4L12 21.5l-8.5-4.8V7.3z"/><path d="M12 12 20.5 7.3M12 12 3.5 7.3M12 12v9.5"/></svg>',
  rev:'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linejoin="round"><ellipse cx="12" cy="18" rx="8" ry="3"/><path d="M4 18 12 3l8 15"/><path d="M17.5 6.5a7 2.2 0 1 1-4-1.6" stroke-dasharray="2 1.6"/></svg>',
  vec:'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="M4 20 18 6"/><path d="M11 6h7v7"/><path d="M4 20h10M4 20V10" opacity=".55"/></svg>',
  int:'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.9" stroke-linecap="round"><path d="M16 3.5c-2.4-.7-3.6.7-3.9 3.2l-1.3 10.6c-.3 2.5-1.5 3.9-3.9 3.2"/><path d="M17 17h4" opacity=".55"/></svg>'
};
const HALLS=[
 {id:'poly',num:'І зал',name:'Көпжақтар',color:'#e76f51',soft:'#fdeee8',dark:'#b5472c',desc:'Платон денелері — барлық жағы бірдей дұрыс көпбұрыш болатын бес дөңес көпжақ. «Жазба» слайдерімен денені жазыққа ашып, «қос дене» режимін көріңіз.'},
 {id:'rev',num:'ІІ зал',name:'Айналу денелері',color:'#2a9d8f',soft:'#e3f4f1',dark:'#1d7268',desc:'Жазық фигураны ось маңайында айналдырсақ, дене пайда болады. «Айналдыру» слайдерін ▶ батырмасымен іске қосып, бұл процесті бақылаңыз.'},
 {id:'vec',num:'ІІІ зал',name:'Векторлар',color:'#4361ee',soft:'#e8edfd',dark:'#2c45b8',desc:'Кеңістіктегі векторлар. Координаталарды өзгертіп, қосынды мен көбейтінділерді, ұшақ пен желдің «векторлық үшбұрышын» зерттеңіз.'},
 {id:'int',num:'IV зал',name:'Интеграл және көлем',color:'#9b5de5',soft:'#f1e9fc',dark:'#6f37b8',desc:'Денені жұқа дискілерге бөліп, көлемін жуықтап есептейміз. n артқан сайын жуық мән интегралға жақындайды.'}
];
const polyP=net=>[...(net?[{k:'net',label:'Жазба',min:0,max:1,step:.01,val:0,anim:true,f:v=>Math.round(v*100)+'%'}]:[]),
  {k:'glass',type:'check',label:'Мөлдір шыны режимі',val:false},{k:'dual',type:'check',label:'Қос (дуал) денені көрсету',val:false}];
const vecP=(a,b)=>[
 {k:'a1',label:'a: x',min:-3,max:3,step:1,val:a[0]},{k:'a2',label:'a: y',min:-3,max:3,step:1,val:a[1]},{k:'a3',label:'a: z',min:-3,max:3,step:1,val:a[2]},
 {k:'b1',label:'b: x',min:-3,max:3,step:1,val:b[0]},{k:'b2',label:'b: y',min:-3,max:3,step:1,val:b[1]},{k:'b3',label:'b: z',min:-3,max:3,step:1,val:b[2]}];
const fSqrt=x=>Math.sqrt(Math.max(0,x)),fLin=x=>x/2,fCirc=x=>Math.sqrt(Math.max(0,4-x*x)),fBar=x=>1.5-x*x/8,fHyp=x=>Math.sqrt(1+x*x);
const CHEOPS={a:230,h:146.6};

const EX=[
 /* ---------- І зал ---------- */
 {hall:'poly',id:'tetra',name:'Тетраэдр',color:'#f4a261',params:polyP(true),build:P=>polyBuild('tetra','#f4a261',P),
  live:P=>P.net>0?`Жазба ашылуы: <b>${Math.round(P.net*100)}%</b><br>Жазба 4 тең үшбұрыштан тұрады.`:'',
  facts:[['Жақтары','4 үшбұрыш'],['Төбелер (В)','4'],['Қырлар (Қ)','6',true],['Платон стихиясы','От']],
  formula:'V = a³√2 / 12,  S = a²√3',
  hist:'Тетраэдр («төрт жақты») — ең қарапайым көпжақ. Платон «Тимей» диалогында бес дұрыс көпжақты табиғат стихияларымен байланыстырған: тетраэдр — от. Евклид «Негіздер» еңбегінің XIII кітабында дұрыс көпжақтардың тек бесеу ғана болатынын дәлелдеген.',
  task:{q:'Тетраэдрдің неше қыры бар? Модельді айналдырып санаңыз.',ans:6,hint:'Әр төбеден 3 қыр шығады, бірақ әр қыр екі төбеге ортақ: 4·3/2.'},
  ggb:'t = Tetrahedron((0,0,0),(2,0,0))\nNet(t, 1)'},
 {hall:'poly',id:'cube',name:'Куб (гексаэдр)',color:'#5aa9e6',params:polyP(true),build:P=>polyBuild('cube','#5aa9e6',P),
  live:P=>P.net>0?`Жазба ашылуы: <b>${Math.round(P.net*100)}%</b><br>Жазба — 6 шаршыдан тұратын «крест». Кубтың 11 түрлі жазбасы бар!`:'',
  facts:[['Жақтары','6 шаршы'],['Төбелер (В)','8'],['Қырлар (Қ)','12'],['Платон стихиясы','Жер']],
  formula:'V = a³,  S = 6a²,  d = a√3',
  hist:'Платон бойынша куб — жер. Ежелгі «Делос есебі» көлемі берілген кубтан екі есе үлкен кубтың қырын тек циркуль мен сызғыш арқылы салуды талап етеді. Мұндай салудың мүмкін емес екенін 1837 жылы француз математигі Пьер Ванцель дәлелдеді.',
  task:{q:'Қыры 3 см кубтың көлемі неше см³?',ans:27,hint:'V = a³.'},
  ggb:'c = Cube((0,0,0),(3,0,0))\nNet(c, 1)'},
 {hall:'poly',id:'octa',name:'Октаэдр',color:'#7bc950',params:polyP(false),build:P=>polyBuild('octa','#7bc950',P),
  facts:[['Жақтары','8 үшбұрыш'],['Төбелер (В)','6'],['Қырлар (Қ)','12'],['Платон стихиясы','Ауа']],
  formula:'В − Қ + Ж = 2  (Эйлер формуласы)',
  hist:'Платон бойынша октаэдр — ауа. Табиғатта алмаз бен флюорит кристалдары жиі октаэдр пішінінде өседі. «Қос дене» режимін қосыңыз: октаэдр жақтарының центрлері кубтың төбелері болады. Кез келген дөңес көпжақ үшін В − Қ + Ж = 2 теңдігін Леонард Эйлер 1750-жылдары тұжырымдаған.',
  task:{q:'Октаэдр үшін В − Қ + Ж өрнегінің мәнін есептеңіз.',ans:2,hint:'Кестедегі сандарды қойыңыз: 6 − 12 + 8.'},
  ggb:'Octahedron((0,0,0),(2,0,0))'},
 {hall:'poly',id:'dodeca',name:'Додекаэдр',color:'#b388eb',params:polyP(false),build:P=>polyBuild('dodeca','#b388eb',P),
  facts:[['Жақтары','12 бесбұрыш'],['Төбелер (В)','20',true],['Қырлар (Қ)','30'],['Платон стихиясы','Ғалам (аспан)']],
  formula:'Бесбұрыш диагоналі : қабырғасы = φ ≈ 1,618',
  hist:'Платон додекаэдрді бүкіл Ғаламмен байланыстырған. Оның жақтары — дұрыс бесбұрыштар, ал дұрыс бесбұрыштың диагоналі мен қабырғасының қатынасы «алтын қимаға» тең: φ = (1 + √5)/2.',
  task:{q:'Додекаэдрдің 12 жағы бар, әрқайсысы — бесбұрыш, әр төбеде 3 жақ түйіседі. Төбелер саны В неше?',ans:20,hint:'Барлық жақтардың төбелері 12·5, әр төбе 3 рет есептелген.'},
  ggb:'Dodecahedron((0,0,0),(1,0,0))'},
 {hall:'poly',id:'icosa',name:'Икосаэдр',color:'#2ec4b6',params:polyP(false),build:P=>polyBuild('icosa','#2ec4b6',P),
  facts:[['Жақтары','20 үшбұрыш'],['Төбелер (В)','12'],['Қырлар (Қ)','30',true],['Платон стихиясы','Су']],
  formula:'Додекаэдр мен икосаэдр — өзара қос (дуал) денелер',
  hist:'Платон бойынша икосаэдр — су. Көптеген вирустардың қабығы (капсиді) икосаэдр пішінді, өйткені бұл бірдей бөлшектерден тұйық қабық құрудың тиімді жолы. «Қос дене» режимін қосыңыз — ішінде додекаэдр пайда болады.',
  task:{q:'Икосаэдрдің 20 жағы бар, әрқайсысы — үшбұрыш, әр қыр екі жаққа ортақ. Қырлар саны Қ неше?',ans:30,hint:'20·3 / 2.'},
  ggb:'Icosahedron((0,0,0),(2,0,0))'},
 {hall:'poly',id:'cheops',real:true,ill:'pyramid',name:'Хеопс пирамидасы',zoom:1.05,
  params:[{k:'net',label:'Жазба',min:0,max:1,step:.01,val:0,anim:true,f:v=>Math.round(v*100)+'%'},{k:'glass',type:'check',label:'Мөлдір шыны режимі',val:false}],
  build:P=>{const a=2.6,h=a*CHEOPS.h/CHEOPS.a;return pyramidNet(4,a/Math.SQRT2,h,-h/2.6,P.net,PI/4).map((p,i)=>({t:'poly',p,c:i?'#e9c46a':'#d4a373',a:P.glass?.35:1,s:'edge'}))},
  live:P=>{const ap=Math.hypot(CHEOPS.h,CHEOPS.a/2);return `Жазба ашылуы: <b>${Math.round(P.net*100)}%</b><br>Бүйір жағының көлбеулігі α = arctg(146,6 / 115) ≈ <b>${fmt(Math.atan(CHEOPS.h/(CHEOPS.a/2))*180/PI,1)}°</b><br>Апофема ≈ <b>${fmt(ap,1)} м</b>`},
  facts:[['Табаны','шаршы, a ≈ 230 м'],['Биіктігі','≈ 146,6 м (бастапқы)'],['Жақтары','4 үшбұрыш + табан'],['Салынған уақыты','б.з.д. XXVI ғ.']],
  formula:'V = ⅓·S<sub>табан</sub>·h = ⅓·a²·h',
  hist:'Гизадағы Хеопс (Хуфу) пирамидасы — дұрыс төртбұрышты пирамида. Ол шамамен 3800 жыл бойы әлемдегі ең биік құрылыс болған. Ежелгі мысырлықтар пирамида көлемін есептей білген: б.з.д. XIX ғасырға жататын Мәскеу папирусында қиық пирамида көлемінің формуласы бар.',
  task:{q:'Пирамиданың табан қабырғасы 230 м, биіктігі 146,6 м. Көлемін миллион м³-пен табыңыз (0,01-ге дейін дөңгелектеңіз).',ans:2.585,hint:'⅓·230²·146,6 ≈ 2 585 000 м³.'},
  ggb:'p = Pyramid((0,0,0),(230,0,0),(230,230,0),(0,230,0),(115,115,146.6))\nNet(p, 1)\nVolume(p)'},
 {hall:'poly',id:'ball',real:true,ill:'ball',name:'Футбол добы',
  params:[{k:'glass',type:'check',label:'Мөлдір шыны режимі',val:false}],
  build:P=>truncIcosa().map(o=>({t:'poly',p:o.p,c:o.pent?'#2b2d42':'#f8f9fa',a:P.glass?.35:1,s:'edge'})),
  facts:[['Жақтары','12 бесбұрыш + 20 алтыбұрыш'],['Төбелер (В)','60'],['Қырлар (Қ)','90',true],['Түрі','Архимед денесі']],
  formula:'Кесілген икосаэдр = икосаэдрдің әр төбесін қырдың ⅓ бөлігінде кесу',
  hist:'Классикалық футбол добы — кесілген икосаэдр, яғни Архимед денелерінің бірі. 1970 жылғы әлем чемпионатының ресми добы осы пішінде тігілген. 1985 жылы ашылған C₆₀ молекуласы (фуллерен) да дәл осындай пішінде, ол үшін 1996 жылы химия бойынша Нобель сыйлығы берілген.',
  task:{q:'Допта 12 бесбұрыш және 20 алтыбұрыш бар. Әр қыр 2 жаққа ортақ. Қырлар саны Қ неше?',ans:90,hint:'(12·5 + 20·6) / 2.'},
  ggb:'Icosahedron((0,0,0),(3,0,0))',ggbNote:'GeoGebra-да кесілген икосаэдрге арнайы команда жоқ: алдымен икосаэдрді салып, оның төбелерін «кесуді» ойша елестетіңіз.'},
 /* ---------- ІІ зал ---------- */
 {hall:'rev',id:'cyl',name:'Цилиндр',params:[SW,{k:'r',label:'r',min:.4,max:1.6,step:.1,val:1},{k:'h',label:'h',min:.5,max:3,step:.1,val:2.2}],
  build:P=>revBody([[0,-P.h/2],[P.r,-P.h/2],[P.r,P.h/2],[0,P.h/2]],false,P.sw,'#5aa9e6'),
  live:P=>`V = πr²h = <b>${fmt(PI*P.r*P.r*P.h,3)}</b><br>S<sub>толық</sub> = 2πr(r + h) = <b>${fmt(2*PI*P.r*(P.r+P.h),3)}</b>`,
  facts:[['Пайда болуы','тіктөртбұрышты қабырғасынан айналдыру'],['Табандары','2 дөңгелек']],
  formula:'V = πr²h,  S = 2πr(r + h)',
  hist:'Цилиндр техникада ең көп кездесетін пішін: құбырлар, цистерналар, банкалар. Архимед цилиндрді оған іштей сызылған шармен салыстыра отырып, шардың көлемі мен бетінің ауданын тапқан.',
  task:{q:'Биіктігін өзгертпей, цилиндрдің радиусын 2 есе арттырсақ, көлемі неше есе артады? Слайдер арқылы тексеріп көріңіз.',ans:4,hint:'Көлем r²-қа пропорционал.'},
  ggb:'Cylinder((0,0,0),(0,0,5),2)'},
 {hall:'rev',id:'cone',name:'Конус',params:[SW,{k:'r',label:'r',min:.4,max:1.6,step:.1,val:1.2},{k:'h',label:'h',min:.5,max:3,step:.1,val:2.4}],
  build:P=>revBody([[0,-P.h/2],[P.r,-P.h/2],[0,P.h/2]],false,P.sw,'#f4a261'),
  live:P=>{const l=Math.hypot(P.r,P.h);return `V = ⅓πr²h = <b>${fmt(PI*P.r*P.r*P.h/3,3)}</b><br>Жасаушы l = √(r² + h²) = <b>${fmt(l,3)}</b><br>S<sub>толық</sub> = πr(r + l) = <b>${fmt(PI*P.r*(P.r+l),3)}</b>`},
  facts:[['Пайда болуы','тікбұрышты үшбұрышты катетінен айналдыру'],['Табаны','1 дөңгелек']],
  formula:'V = ⅓πr²h,  S = πr(r + l)',
  hist:'Конус көлемі табаны мен биіктігі бірдей цилиндр көлемінің үштен біріне тең екенін Демокрит болжаған, ал Книдтік Евдокс (б.з.д. IV ғ.) қатаң дәлелдеген. Пергалық Аполлоний «Конустық қималар» еңбегінде эллипс, парабола және гиперболаны конустың жазықтықпен қимасы ретінде зерттеген.',
  task:{q:'Табанының радиусы мен биіктігі бірдей цилиндр мен конус берілген. V<sub>цил</sub> : V<sub>кон</sub> неге тең?',ans:3,hint:'πr²h және ⅓πr²h формулаларын салыстырыңыз.'},
  ggb:'Cone((0,0,0),(0,0,4),3)'},
 {hall:'rev',id:'sphere',name:'Шар',params:[SW,{k:'r',label:'r',min:.4,max:2,step:.1,val:1.5}],
  build:P=>{const pr=[];for(let i=0;i<=24;i++){const t=-PI/2+PI*i/24;pr.push([P.r*Math.cos(t),P.r*Math.sin(t)]);}return revBody(pr,false,P.sw,'#2ec4b6')},
  live:P=>`V = ⁴⁄₃·πr³ = <b>${fmt(4/3*PI*P.r**3,3)}</b><br>S = 4πr² = <b>${fmt(4*PI*P.r*P.r,3)}</b>`,
  facts:[['Пайда болуы','жарты дөңгелекті диаметрінен айналдыру']],
  formula:'V = ⁴⁄₃·πr³,  S = 4πr²',
  hist:'Архимед шар көлемі сырттай сызылған цилиндр көлемінің ⅔ бөлігіне тең екенін дәлелдеп, осы сызбаны (цилиндр ішіндегі шарды) өз құлпытасына салуды өсиет еткен.',
  task:{q:'Радиусы 3-ке тең шардың көлемін табыңыз (π арқылы жазуға болады, мысалы 12π).',ans:36*PI,hint:'V = ⁴⁄₃·π·3³.'},
  ggb:'Sphere((0,0,0),3)'},
 {hall:'rev',id:'torus',name:'Тор',params:[SW,{k:'R',label:'R',min:1,max:2,step:.1,val:1.5},{k:'r',label:'r',min:.2,max:.9,step:.05,val:.55}],
  build:P=>{const pr=[];for(let i=0;i<24;i++){const t=2*PI*i/24;pr.push([P.R+P.r*Math.cos(t),P.r*Math.sin(t)]);}return revBody(pr,true,P.sw,'#f9844a')},
  live:P=>`V = 2π²Rr² = <b>${fmt(2*PI*PI*P.R*P.r*P.r,3)}</b><br>S = 4π²Rr = <b>${fmt(4*PI*PI*P.R*P.r,3)}</b>`,
  facts:[['Пайда болуы','дөңгелекті өзін қимайтын осьтен айналдыру'],['R','айналу радиусы'],['r','дөңгелек радиусы']],
  formula:'V = πr² · 2πR = 2π²Rr²',
  hist:'Тор көлемін Папп–Гульден теоремасымен табуға болады: айналу денесінің көлемі = фигура ауданы × оның центрі жүріп өтетін шеңбер ұзындығы. Теореманы Александриялық Папп (IV ғ.) тұжырымдаған, Пауль Гульден 1641 жылы қайта ашқан.',
  task:{q:'R = 3, r = 1 тордың көлемін табыңыз (π арқылы жазуға болады).',ans:2*PI*PI,hint:'V = 2π²·3·1².'},
  ggb:'Surface((3+cos(u))cos(v), (3+cos(u))sin(v), sin(u), u, 0, 2π, v, 0, 2π)'},
 {hall:'rev',id:'pisa',real:true,ill:'pisa',name:'Пиза мұнарасы',zoom:.95,
  params:[{k:'tilt',label:'Көлбеу θ',min:0,max:10,step:.5,val:4,f:v=>fmt(v,1)+'°'}],
  build:pisa,
  live:(P,s)=>`Биіктігі H ≈ <b>56 м</b>, көлбеуі θ = <b>${fmt(P.tilt,1)}°</b><br>`+(s?`Ұшының ауытқуы d = H·sin θ ≈ <b>${fmt(56*Math.sin(rad(P.tilt)),2)} м</b>`:'Ауытқу d = H·sin θ — тапсырманы шешкен соң көрсетіледі.'),
  facts:[['Орналасқан жері','Пиза, Италия'],['Биіктігі','≈ 56 м'],['Қабаттары','8'],['Қазіргі көлбеуі','≈ 4°']],
  formula:'d = H·sin θ  (цилиндрдің ығысуы)',
  hist:'Құрылысы 1173 жылы басталып, екі ғасырға жуық созылды. Жұмсақ топыраққа байланысты мұнара салыну кезінде-ақ қисая бастады. 1990–2001 жылдары жүргізілген нығайту жұмыстарынан кейін көлбеуі шамамен 4°-қа дейін азайды. Аңыз бойынша Галилей осы мұнарадан денелерді тастап, еркін құлау заңын тексерген.',
  task:{q:'Мұнараның биіктігі 56 м, көлбеу бұрышы 4°. Оның ұшы тік сызықтан қанша метрге ауытқиды (0,1-ге дейін)?',ans:56*Math.sin(rad(4)),hint:'d = 56·sin 4°, sin 4° ≈ 0,0698.'},
  ggb:'Cylinder((0,0,0),(56*sin(4°),0,56*cos(4°)),8)'},
 {hall:'rev',id:'yurt',real:true,ill:'yurt',name:'Киіз үй',zoom:1.05,
  params:[{k:'asm',label:'Құрастыру',min:0,max:1,step:.01,val:1,anim:true,f:v=>Math.round(v*100)+'%'}],
  build:yurt,
  live:P=>`Құрастыру: <b>${Math.round(P.asm*100)}%</b><br>${P.asm<.5?'Кереге (цилиндр) көтеріліп жатыр…':P.asm<1?'Уықтар мен шаңырақ (күмбез) орнатылуда…':'Киіз үй дайын! ✓'}`,
  facts:[['Кереге','цилиндр'],['Уықтар','конусқа жақын күмбез'],['Шаңырақ','шеңбер'],['Диаметрі','әдетте 5–8 м']],
  formula:'V ≈ πR²h<sub>кереге</sub> + V<sub>күмбез</sub>',
  hist:'Киіз үй — көшпенділердің жиналмалы баспанасы, геометрияның тұрмыстағы тамаша үлгісі. Кереге цилиндрлік қабырғаны, уықтар конусқа жақын күмбезді, шаңырақ шеңберді құрайды. Дөңгелек пішін желге төзімді, ал берілген аудан үшін шеңбердің периметрі ең кіші болғандықтан, қабырғаға материал аз жұмсалады.',
  task:{q:'Киіз үйдің кереге бөлігі — радиусы 3 м, биіктігі 1,5 м цилиндр. Осы бөліктің көлемін табыңыз (π арқылы жазуға болады).',ans:13.5*PI,hint:'V = π·3²·1,5.'},
  ggb:'Cylinder((0,0,0),(0,0,1.5),3)\nCone((0,0,1.5),(0,0,3),3)'},
 {hall:'rev',id:'bayterek',real:true,ill:'bayterek',name:'Бәйтерек',zoom:.9,pitch:.25,
  params:[{k:'sun',label:'Күн',min:0,max:360,step:5,val:40,anim:true,f:v=>Math.round(v)+'°'}],
  build:bayterek,
  live:P=>`Күннің бағыты: <b>${Math.round(P.sun)}°</b><br>Күнді жылжытып, алтын шардың жарық және көлеңке жақтарын бақылаңыз.`,
  facts:[['Орналасқан жері','Астана'],['Биіктігі','97 м'],['Шар диаметрі','22 м'],['Ашылған жылы','2002']],
  formula:'V = ⁴⁄₃·πR³ = πD³ / 6',
  hist:'Астанадағы Бәйтерек монументі 2002 жылы ашылған. Биіктігі 97 м — елорданың Астанаға көшірілген 1997 жылын білдіреді. Ұшар басындағы диаметрі 22 м алтын түсті шар Самұрық құстың бәйтерек басына салған алтын жұмыртқасы туралы аңызды бейнелейді.',
  task:{q:'Бәйтеректің шарының диаметрі 22 м. Шардың көлемін м³-пен табыңыз (бүтінге дейін).',ans:4/3*PI*11**3,hint:'R = 11 м, V = ⁴⁄₃·π·11³.'},
  ggb:'Cylinder((0,0,0),(0,0,75),2)\nSphere((0,0,86),11)'},
 /* ---------- ІІІ зал ---------- */
 {hall:'vec',id:'vsum',name:'Векторлардың қосындысы',zoom:.8,params:vecP([2,0,1],[0,2,1]),
  build:P=>vecScene(P,'sum'),live:P=>vecLive(P,'sum'),
  facts:[['Ереже','параллелограмм / үшбұрыш'],['Координаталар','сәйкесінше қосылады']],
  formula:'a + b = (a₁+b₁; a₂+b₂; a₃+b₃),  |a| = √(a₁² + a₂² + a₃²)',
  hist:'Күштерді параллелограмм ережесімен қосуды Симон Стевин (1586) және Исаак Ньютон «Натурфилософияның математикалық бастамалары» (1687) еңбегінде қолданған. Бұл ереже физикадағы күштерді, жылдамдықтарды, орын ауыстыруларды қосудың негізі.',
  task:{q:'a = (2; 3; 6) векторының ұзындығын табыңыз.',ans:7,hint:'|a| = √(4 + 9 + 36).'},
  ggb:'a = Vector((2, 0, 1))\nb = Vector((0, 2, 1))\nc = a + b'},
 {hall:'vec',id:'vdot',name:'Скаляр көбейтінді',zoom:.8,params:vecP([3,0,0],[2,2,1]),
  build:P=>vecScene(P,'dot'),live:P=>vecLive(P,'dot'),
  facts:[['Нәтижесі','сан (скаляр)'],['a·b = 0','векторлар перпендикуляр'],['Қызғылт вектор','b-ның a-ға проекциясы']],
  formula:'a·b = a₁b₁ + a₂b₂ + a₃b₃ = |a|·|b|·cos φ',
  hist:'«Вектор» терминін Уильям Гамильтон кватерниондар теориясы аясында (1840-жж.) енгізген. Скаляр және векторлық көбейтінділердің қазіргі жазылуын Джозайя Гиббс пен Оливер Хевисайд 1880-жылдары қалыптастырған. Физикада күштің жұмысы A = F·s — скаляр көбейтінді.',
  task:{q:'a = (4; 0; 0) және b = (4; 4; 0) векторларының арасындағы бұрышты градуспен табыңыз.',ans:45,hint:'cos φ = 16 / (4·4√2).'},
  ggb:'a = Vector((3, 0, 0))\nb = Vector((2, 2, 1))\nDot(a, b)\nAngle(a, b)'},
 {hall:'vec',id:'vcross',name:'Векторлық көбейтінді',zoom:.75,params:vecP([2,0,0],[1,2,0]),
  build:P=>vecScene(P,'cross'),live:P=>vecLive(P,'cross'),
  facts:[['Нәтижесі','a мен b-ға перпендикуляр вектор'],['Ұзындығы','параллелограмм ауданы'],['Бағыты','оң бұранда ережесі']],
  formula:'a × b = (a₂b₃ − a₃b₂; a₃b₁ − a₁b₃; a₁b₂ − a₂b₁)',
  hist:'Векторлық көбейтінді физикада күш моментін, магнит өрісіндегі Лоренц күшін, импульс моментін есептеуде қолданылады. Герман Грассман 1844 жылғы «Кеңею туралы ілім» еңбегінде көпөлшемді векторлық алгебраның негізін қалаған.',
  task:{q:'a = (5; 0; 0) және b = (0; 4; 0) векторларына салынған параллелограмның ауданын табыңыз.',ans:20,hint:'a × b = (0; 0; 20).'},
  ggb:'a = Vector((2, 0, 0))\nb = Vector((1, 2, 0))\nc = Cross(a, b)'},
 {hall:'vec',id:'plane',real:true,ill:'plane',name:'Ұшақ және жел',zoom:.72,pitch:.95,yaw:.15,
  params:[{k:'v',label:'Ұшақ, км/сағ',min:100,max:300,step:10,val:250},{k:'course',label:'Ұшақ бағыты',min:0,max:345,step:15,val:0,f:v=>v+'°'},
          {k:'w',label:'Жел, км/сағ',min:0,max:80,step:5,val:60},{k:'wdir',label:'Жел бағыты',min:0,max:345,step:15,val:90,anim:true,f:v=>Math.round(v)+'°'}],
  build:planeScene,live:planeLive,
  facts:[['v','ұшақтың ауаға қатысты жылдамдығы'],['w','жел жылдамдығы'],['u = v + w','жерге қатысты жылдамдық'],['Бағыт','0° — солтүстік, 90° — шығыс']],
  formula:'u = v + w,  |u| = √(u<sub>x</sub>² + u<sub>y</sub>²)',
  hist:'Ұшқыштар мен навигаторлар «навигациялық (жел) үшбұрышын» пайдаланады: ұшақтың ауаға қатысты жылдамдық векторы мен жел векторының қосындысы оның жерге қатысты нақты жылдамдығын береді. Сондықтан ұшқыш желге қарсы аздап бұрылып ұшады. Дәл осы есеп өзеннің ағысына қарсы жүзетін қайыққа да қатысты.',
  task:{q:'Ұшақ солтүстікке 400 км/сағ жылдамдықпен ұшып барады, батысқа қарай 90 км/сағ жел соғады. Ұшақтың жерге қатысты жылдамдығы қандай (км/сағ)?',ans:410,hint:'|u| = √(400² + 90²).'},
  ggb:'v = Vector((0, 400))\nw = Vector((-90, 0))\nu = v + w\nLength(u)'},
 /* ---------- IV зал ---------- */
 {hall:'int',id:'isqrt',name:'y = √x параболоиды',zoom:.9,params:intP,
  build:P=>intScene(fSqrt,0,4,P),live:(P,s)=>intLive(fSqrt,0,4,P,8*PI,'8π',s),
  facts:[['Функция','y = √x'],['Аралық','[0; 4]'],['Ось','Ox осі']],
  formula:'V = π ∫ₐᵇ f(x)² dx',
  hist:'Айналу параболоиды — спутник антенналары, прожекторлар мен телескоп айналарының пішіні: оське параллель түскен сәулелер шағылысқаннан кейін бір нүктеге — фокусқа жиналады. Көлемін табу үшін денені жұқа дискілерге бөліп, олардың көлемдерін қосамыз.',
  task:{q:'y = √x қисығын [0; 4] аралығында Ox осінен айналдырғанда пайда болатын дененің көлемін табыңыз (π арқылы жазуға болады).',ans:8*PI,hint:'V = π∫₀⁴ x dx.'},
  ggb:'f(x) = If(0 <= x <= 4, sqrt(x))\nSurface(f, 2π)\nV = Integral(π*x, 0, 4)'},
 {hall:'int',id:'ilin',name:'y = x/2 конусы',zoom:.9,params:intP,
  build:P=>intScene(fLin,0,4,P),live:(P,s)=>intLive(fLin,0,4,P,16*PI/3,'16π/3',s),
  facts:[['Функция','y = x/2'],['Аралық','[0; 4]'],['Нәтиже','r = 2, h = 4 конус']],
  formula:'V = π ∫₀⁴ (x/2)² dx',
  hist:'Бонавентура Кавальери 1635 жылы мынадай принципті тұжырымдаған: екі дененің бірдей биіктіктегі қималарының аудандары тең болса, олардың көлемдері де тең. Дискілер әдісі — осы идеяның жалғасы. Мұнда интеграл мектептегі ⅓πr²h формуласын береді.',
  task:{q:'y = x/2 түзуін [0; 4] аралығында Ox осінен айналдырғандағы конустың көлемін табыңыз.',ans:16*PI/3,hint:'π∫₀⁴ x²/4 dx = π·64/12.'},
  ggb:'f(x) = If(0 <= x <= 4, x/2)\nSurface(f, 2π)\nV = Integral(π*x^2/4, 0, 4)'},
 {hall:'int',id:'icirc',name:'Шар — интеграл арқылы',zoom:.9,params:intP,
  build:P=>intScene(fCirc,-2,2,P),live:(P,s)=>intLive(fCirc,-2,2,P,32*PI/3,'32π/3',s),
  facts:[['Функция','y = √(4 − x²)'],['Аралық','[−2; 2]'],['Нәтиже','R = 2 шар']],
  formula:'V = π ∫₋ᵣʳ (R² − x²) dx = ⁴⁄₃·πR³',
  hist:'Ньютон мен Лейбниц XVII ғасырдың соңында интегралдық есептеуді жүйелі әдіске айналдырды: ∫ₐᵇ f(x)dx = F(b) − F(a). Сол арқылы Архимед геометриялық жолмен тапқан шар көлемін бірнеше жолда шығаруға болады.',
  task:{q:'R = 2 шардың көлемін интеграл арқылы табыңыз: V = π∫₋₂² (4 − x²) dx.',ans:32*PI/3,hint:'Алғашқы функция: 4x − x³/3.'},
  ggb:'f(x) = If(-2 <= x <= 2, sqrt(4 - x^2))\nSurface(f, 2π)\nV = Integral(π*(4 - x^2), -2, 2)'},
 {hall:'int',id:'barrel',real:true,ill:'barrel',name:'Кеплер бөшкесі',zoom:.95,params:intP,
  build:P=>intScene(fBar,-2,2,P),live:(P,s)=>intLive(fBar,-2,2,P,7.2*PI,'36π/5',s),
  facts:[['Функция','y = 1,5 − x²/8'],['Аралық','[−2; 2]'],['Ортасындағы радиус','1,5'],['Шетіндегі радиус','1']],
  formula:'V = π ∫₋₂² (1,5 − x²/8)² dx',
  hist:'1613 жылы Иоганн Кеплер үйлену тойына шарап сатып алғанда, сатушылардың бөшке көлемін бір таяқпен «шамалап» өлшейтініне таң қалған. Осыдан кейін ол 1615 жылы «Шарап бөшкелерінің жаңа стереометриясы» еңбегін жазып, денені шексіз жұқа қабаттарға бөлу идеясын қолданды — бұл интегралдық есептеудің алғышарттарының бірі болды.',
  task:{q:'Бөшкенің көлемін табыңыз: V = π∫₋₂² (1,5 − x²/8)² dx (π арқылы жазуға болады).',ans:7.2*PI,hint:'(1,5 − x²/8)² = 2,25 − 0,375x² + x⁴/64.'},
  ggb:'f(x) = If(-2 <= x <= 2, 1.5 - x^2/8)\nSurface(f, 2π)\nV = Integral(π*(1.5 - x^2/8)^2, -2, 2)'},
 {hall:'int',id:'hyper',real:true,ill:'tower',name:'Гиперболоид мұнара',zoom:.95,
  params:intP.map(p=>p.k==='n'?Object.assign({},p,{val:8}):p),
  build:P=>intScene(fHyp,-1.5,1.5,P,true),live:(P,s)=>intLive(fHyp,-1.5,1.5,P,5.25*PI,'21π/4',s),
  facts:[['Функция','y = √(1 + x²)'],['Аралық','[−1,5; 1,5]'],['Беті','бір қуысты гиперболоид']],
  formula:'V = π ∫₋₁,₅¹'+',⁵ (1 + x²) dx',
  hist:'Бір қуысты гиперболоид түзу сызықтардан тұрады, сондықтан оны тік металл белдіктерден құрастыруға болады. Орыс инженері Владимир Шухов 1896 жылы әлемдегі алғашқы гиперболоидты мұнараны жобалаған. Жылу электр станцияларының градирнялары да осындай пішінде: берік әрі материал аз жұмсалады.',
  task:{q:'Мұнара моделінің көлемін табыңыз: V = π∫ (1 + x²) dx, мұнда x ∈ [−1,5; 1,5].',ans:5.25*PI,hint:'Алғашқы функция: x + x³/3.'},
  ggb:'f(x) = If(-1.5 <= x <= 1.5, sqrt(1 + x^2))\nSurface(f, 2π)\nV = Integral(π*(1 + x^2), -1.5, 1.5)'}
];
EX.find(e=>e.id==='hyper').formula='V = π ∫ (1 + x²) dx,  x ∈ [−1,5; 1,5]';


const $=id=>document.getElementById(id);
let solved={};try{solved=JSON.parse(localStorage.getItem('math-museum-solved')||'{}')||{}}catch(e){}
let cur=EX[0],P={},scene=[],sunDir=null,yaw=.75,pitch=.5,zoom=1,auto=!matchMedia('(prefers-reduced-motion: reduce)').matches;
function buildScene(){scene=cur.build(P);sunDir=P.sun!=null?unit([Math.cos(rad(P.sun)),.55,Math.sin(rad(P.sun))]):null;}
function progress(){const n=EX.filter(e=>solved[e.id]).length;$('progress-bar').style.width=100*n/EX.length+'%';$('progress-text').textContent=`${n} / ${EX.length} тапсырма орындалды`;}
function list(){const el=$('exhibit-list');el.replaceChildren();for(const e of EX.filter(e=>e.hall===cur.hall)){const b=document.createElement('button');b.textContent=e.name+(solved[e.id]?' ✓':'');b.classList.toggle('active',e===cur);b.onclick=()=>select(e);el.append(b);}}
function select(e){cur=e;P={};for(const p of e.params||[])P[p.k]=p.val;zoom=e.zoom||1;yaw=e.yaw??.75;pitch=e.pitch??.5;buildScene();list();$('model-title').textContent=e.name;$('exhibit-title').textContent=e.name;$('exhibit-description').innerHTML=e.facts.map(f=>`<div>${f[0]}: <b>${f[2]&&!solved[e.id]?'?':f[1]}</b></div>`).join('');$('exhibit-formula').textContent=e.formula;$('exhibit-history').textContent=e.hist;$('task-question').textContent=e.task.q;$('task-answer').value='';$('task-feedback').textContent=solved[e.id]?'Тапсырма орындалды ✓':'';$('task-feedback').className=solved[e.id]?'success':'';
const panel=$('exhibit-parameters');panel.replaceChildren();const live=document.createElement('div');function update(){buildScene();live.innerHTML=e.live?e.live(P,!!solved[e.id]):'';}
for(const p of e.params||[]){const label=document.createElement('label'),inp=document.createElement('input'),out=document.createElement('span');label.textContent=p.label+' ';inp.type=p.type==='check'?'checkbox':'range';if(inp.type==='checkbox')inp.checked=P[p.k];else{inp.min=p.min;inp.max=p.max;inp.step=p.step;inp.value=P[p.k];out.textContent=p.f?p.f(P[p.k]):fmt(P[p.k]);}label.append(out,inp);inp.oninput=()=>{P[p.k]=inp.type==='checkbox'?inp.checked:Number(inp.value);out.textContent=inp.type==='checkbox'?'':p.f?p.f(P[p.k]):fmt(P[p.k]);update();};panel.append(label);}panel.append(live);update();
$('ggb-command').textContent=e.ggb||'';}
const link=document.querySelector('.geogebra-button');const g=document.createElement('div');g.innerHTML='<h4>GeoGebra командалары</h4><pre id="ggb-command" style="white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px"></pre><button id="copy-ggb" type="button">Кодты көшіру</button><p style="font-size:12px;margin-top:8px">Телефондағы GeoGebra 3D Calculator қолданбасына командаларды енгізіңіз. Қолдау болса, AR режимін ашыңыз.</p>';link.before(g);$('copy-ggb').onclick=async()=>{try{await navigator.clipboard.writeText(cur.ggb);$('copy-ggb').textContent='Көшірілді ✓';}catch(e){$('copy-ggb').textContent='Команданы қолмен көшіріңіз';}};
document.querySelectorAll('[data-open]').forEach(b=>b.onclick=()=>{select(EX.find(e=>e.hall===b.dataset.open));$('laboratory').scrollIntoView({behavior:'smooth'});});
$('check-answer').onclick=()=>{const raw=$('task-answer').value.trim().replace(',','.');const v=raw?Number(raw):NaN;const ok=Number.isFinite(v)&&Math.abs(v-cur.task.ans)<=Math.max(.01,Math.abs(cur.task.ans)*.005);const f=$('task-feedback');f.className=ok?'success':'error';if(ok){solved[cur.id]=true;try{localStorage.setItem('math-museum-solved',JSON.stringify(solved))}catch(e){}progress();list();select(cur);f.textContent='Дұрыс! ✓';}else f.textContent='Сандық жауапты енгізіңіз. Кеңес: '+cur.task.hint;};
$('task-answer').onkeydown=e=>{if(e.key==='Enter')$('check-answer').click();};
$('theme-toggle').onclick=()=>{document.body.classList.toggle('light-mode');$('theme-toggle').textContent=document.body.classList.contains('light-mode')?'☾':'☀';};
$('certificate-button').onclick=()=>{const n=EX.filter(e=>solved[e.id]).length;if(n!==EX.length){alert(`Сертификат үшін барлық ${EX.length} тапсырманы орындаңыз. Қазір: ${n}`);return;}const name=prompt('Аты-жөніңіз:');if(!name?.trim())return;const w=window.open('','_blank');if(!w){alert('Жаңа терезеге рұқсат беріңіз.');return;}w.document.body.style.cssText='font:24px Georgia;text-align:center;padding:80px;border:8px double #8b5cf6';for(const t of ['MATH MUSEUM 3D','СЕРТИФИКАТ',name,`Барлық ${EX.length} тапсырманы орындады`,new Date().toLocaleDateString('kk-KZ')]){const p=w.document.createElement('p');p.textContent=t;w.document.body.append(p);}w.print();};
/* ================= 3D рендер ================= */
const cv=$('model-canvas'),ctx=cv.getContext('2d');let W=600,H=400;
function resize(){const r=cv.getBoundingClientRect(),d=window.devicePixelRatio||1;
  W=Math.max(200,r.width);H=Math.max(200,r.height);cv.width=W*d;cv.height=H*d;ctx.setTransform(d,0,0,d,0,0);}
if(window.ResizeObserver)new ResizeObserver(resize).observe(cv);else window.addEventListener('resize',resize);
const hexc={};const hex=c=>hexc[c]||(hexc[c]=(n=>[(n>>16)&255,(n>>8)&255,n&255])(parseInt(c.slice(1),16)));
const LD=unit([-.4,.7,.9]);
function draw(){
  ctx.clearRect(0,0,W,H);
  const cy=Math.cos(yaw),sy=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);
  const K=zoom*Math.min(W,H)/5.4,CX=W/2,CY=H/2+14;
  const view=p=>{const x=p[0]*cy+p[2]*sy,z=-p[0]*sy+p[2]*cy,y=p[1];return[x,y*cp-z*sp,y*sp+z*cp]};
  const scr=v=>{const s=9/(9-v[2]);return[CX+v[0]*s*K,CY-v[1]*s*K]};
  const g=ctx.createRadialGradient(CX,CY+K*2.1,0,CX,CY+K*2.1,K*2.3);
  g.addColorStop(0,'rgba(60,50,30,.16)');g.addColorStop(1,'rgba(60,50,30,0)');
  ctx.fillStyle=g;ctx.beginPath();ctx.ellipse(CX,CY+K*2.1,K*2.3,K*.42,0,0,7);ctx.fill();
  const L=sunDir?unit(view(sunDir)):LD;
  const Q=[],labels=[];
  for(const it of scene){
    if(it.t==='poly'){
      const vp=it.p.map(view);let nx=0,ny=0,nz=0,zs=0;
      for(let i=0;i<vp.length;i++){const a=vp[i],b=vp[(i+1)%vp.length];
        nx+=(a[1]-b[1])*(a[2]+b[2]);ny+=(a[2]-b[2])*(a[0]+b[0]);nz+=(a[0]-b[0])*(a[1]+b[1]);zs+=a[2];}
      const nl=Math.hypot(nx,ny,nz);if(nl<1e-12)continue;
      let n=[nx/nl,ny/nl,nz/nl],sh;
      if(sunDir&&it.o){const cw=cent(it.p),o=it.o==='axis'?[0,cw[1],0]:it.o;if(dot(n,view(sub(cw,o)))<0)n=mul(n,-1);
        sh=.32+.68*Math.max(0,dot(n,L));}
      else sh=.5+.5*Math.abs(dot(n,L));
      Q.push({z:zs/vp.length,k:0,pts:vp.map(scr),it,sh});
    }else if(it.t==='label'){labels.push({p:scr(view(it.p)),it,text:it.text});}
    else{const va=view(it.a),vb=view(it.b);
      Q.push({z:(va[2]+vb[2])/2+.001,k:1,pa:scr(va),pb:scr(vb),it});
      if(it.label)labels.push({p:scr(vb),it,text:it.label});}
  }
  Q.sort((a,b)=>a.z-b.z);
  for(const q of Q){
    const it=q.it;
    if(q.k===0){
      const c=hex(it.c),m=Math.min(1.08,q.sh),col=`rgba(${Math.min(255,Math.round(c[0]*m))},${Math.min(255,Math.round(c[1]*m))},${Math.min(255,Math.round(c[2]*m))},${it.a})`;
      ctx.beginPath();q.pts.forEach((p,i)=>i?ctx.lineTo(p[0],p[1]):ctx.moveTo(p[0],p[1]));ctx.closePath();
      ctx.fillStyle=col;ctx.fill();
      if(it.s==='edge'){ctx.strokeStyle=EDGE;ctx.lineWidth=1.3;ctx.stroke();}
      else if(it.s==='mesh'&&it.a>=1){ctx.strokeStyle=col;ctx.lineWidth=.7;ctx.stroke();}
      else if(it.s==='disc'){ctx.strokeStyle='rgba(8,60,90,.3)';ctx.lineWidth=.5;ctx.stroke();}
    }else{
      ctx.strokeStyle=it.c;ctx.lineWidth=it.w;ctx.setLineDash(it.dash?[5,4]:[]);ctx.lineCap='round';
      ctx.beginPath();ctx.moveTo(q.pa[0],q.pa[1]);ctx.lineTo(q.pb[0],q.pb[1]);ctx.stroke();ctx.setLineDash([]);
      if(it.t==='arrow'){const dx=q.pb[0]-q.pa[0],dy=q.pb[1]-q.pa[1],l=Math.hypot(dx,dy);
        if(l>4){const ux=dx/l,uy=dy/l,s=Math.min(12,l*.4)+it.w;
          ctx.fillStyle=it.c;ctx.beginPath();ctx.moveTo(q.pb[0],q.pb[1]);
          ctx.lineTo(q.pb[0]-ux*s-uy*s*.45,q.pb[1]-uy*s+ux*s*.45);ctx.lineTo(q.pb[0]-ux*s+uy*s*.45,q.pb[1]-uy*s-ux*s*.45);ctx.closePath();ctx.fill();}}
    }
  }
  ctx.font='700 14px Nunito,"Segoe UI",Arial,sans-serif';ctx.lineJoin='round';
  for(const L2 of labels){const x=L2.p[0]+7,y=L2.p[1]-7;ctx.strokeStyle='rgba(255,255,255,.9)';ctx.lineWidth=4;ctx.strokeText(L2.text,x,y);ctx.fillStyle=L2.it.c;ctx.fillText(L2.text,x,y);}
}
function loop(){if(auto&&!drag)yaw+=.004;draw();requestAnimationFrame(loop);}

/* ================= басқару ================= */
let drag=false,lx=0,ly=0,pinch=null;
cv.addEventListener('pointerdown',e=>{drag=true;lx=e.clientX;ly=e.clientY;try{cv.setPointerCapture(e.pointerId)}catch(_){}});
cv.addEventListener('pointermove',e=>{if(!drag||pinch)return;yaw+=(e.clientX-lx)*.01;pitch=Math.max(-1.4,Math.min(1.45,pitch+(e.clientY-ly)*.01));lx=e.clientX;ly=e.clientY;});
const end=()=>{drag=false};cv.addEventListener('pointerup',end);cv.addEventListener('pointercancel',end);
cv.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.max(.35,Math.min(3,zoom*(e.deltaY<0?1.1:.9)));},{passive:false});
cv.addEventListener('touchstart',e=>{if(e.touches.length===2){const[a,b]=e.touches;pinch={d:Math.hypot(a.clientX-b.clientX,a.clientY-b.clientY),z:zoom};}},{passive:true});
cv.addEventListener('touchmove',e=>{if(pinch&&e.touches.length===2){const[a,b]=e.touches;zoom=Math.max(.35,Math.min(3,pinch.z*Math.hypot(a.clientX-b.clientX,a.clientY-b.clientY)/pinch.d));}},{passive:true});
cv.addEventListener('touchend',e=>{if(e.touches.length<2)pinch=null;});
$('rotate-button').onclick=()=>{auto=!auto;$('rotate-button').classList.toggle('active',auto);};$('zoom-in').onclick=()=>zoom=Math.min(2.5,zoom*1.15);$('zoom-out').onclick=()=>zoom=Math.max(.35,zoom/1.15);$('reset-model').onclick=()=>{zoom=cur.zoom||1;yaw=cur.yaw??.75;pitch=cur.pitch??.5;};
const hc=$('hero-canvas'),hx=hc.getContext('2d');const hero=solid('icosa');let angle=0;function heroLoop(){const w=hc.clientWidth,h=hc.clientHeight,d=devicePixelRatio||1;if(hc.width!==Math.round(w*d)||hc.height!==Math.round(h*d)){hc.width=Math.round(w*d);hc.height=Math.round(h*d);}hx.setTransform(d,0,0,d,0,0);hx.clearRect(0,0,w,h);if(!matchMedia('(prefers-reduced-motion: reduce)').matches)angle+=.007;const k=Math.min(w,h)*.20;const faces=hero.map(f=>f.map(([x,y,z])=>{const X=x*Math.cos(angle)+z*Math.sin(angle),Z=-x*Math.sin(angle)+z*Math.cos(angle);return [X,y*.9-Z*.435,y*.435+Z*.9];})).sort((a,b)=>cent(a)[2]-cent(b)[2]);for(const f of faces){hx.beginPath();f.forEach(([x,y,z],i)=>{const q=7/(7-z);hx[i?'lineTo':'moveTo'](w/2+x*k*q,h/2-y*k*q);});hx.closePath();hx.fillStyle=`rgba(139,92,246,${.18+(cent(f)[2]+1.7)*.13})`;hx.fill();hx.strokeStyle='#a78bfa';hx.lineWidth=1.5;hx.stroke();}requestAnimationFrame(heroLoop);}
resize();select(EX[0]);progress();loop();heroLoop();})();


// ======================================
// PREMIUM MUSEUM FEATURES
// ======================================

(function () {

    "use strict";

    function initPremiumFeatures() {

        const searchInput =
            document.getElementById("exhibit-search");

        const exhibitList =
            document.getElementById("exhibit-list");

        const canvas =
            document.getElementById("model-canvas");

        const modelContainer =
            document.querySelector(".model-container");

        const fullscreenButton =
            document.getElementById("fullscreen-button");

        const gridButton =
            document.getElementById("grid-button");

        const screenshotButton =
            document.getElementById("screenshot-button");

        const tourButton =
            document.getElementById("auto-tour");

        let tourTimer = null;

        // Notification

        function notify(message) {

            document.querySelector(
                ".museum-notification"
            )?.remove();

            const notification =
                document.createElement("div");

            notification.className =
                "museum-notification";

            notification.textContent = message;

            document.body.appendChild(notification);

            setTimeout(() => {
                notification.remove();
            }, 3000);
        }

        // Exhibit search

        function filterExhibits() {

            const query =
                searchInput.value.trim().toLowerCase();

            const exhibits =
                exhibitList.querySelectorAll("button");

            exhibits.forEach(button => {

                const name =
                    button.textContent.toLowerCase();

                button.hidden =
                    !name.includes(query);

            });
        }

        searchInput.addEventListener(
            "input",
            filterExhibits
        );

        const observer = new MutationObserver(
            filterExhibits
        );

        observer.observe(exhibitList, {
            childList: true,
            subtree: true
        });

        // Fullscreen mode

        fullscreenButton.addEventListener(
            "click",
            async () => {

                try {

                    if (!document.fullscreenElement) {

                        await modelContainer.requestFullscreen();

                    } else {

                        await document.exitFullscreen();

                    }

                } catch (error) {

                    notify("Толық экран режимі қолжетімсіз");

                }
            }
        );

        document.addEventListener(
            "fullscreenchange",
            () => {

                fullscreenButton.textContent =
                    document.fullscreenElement
                        ? "⛶ Экраннан шығу"
                        : "⛶ Толық экран";

                window.dispatchEvent(
                    new Event("resize")
                );

            }
        );

        // Background grid

        gridButton.addEventListener(
            "click",
            () => {

                const enabled =
                    canvas.classList.toggle("grid-enabled");

                gridButton.classList.toggle(
                    "active",
                    enabled
                );

                notify(
                    enabled
                        ? "Тор қосылды"
                        : "Тор өшірілді"
                );

            }
        );

        // Save model as PNG

        screenshotButton.addEventListener(
            "click",
            () => {

                try {

                    const image =
                        document.createElement("canvas");

                    image.width = canvas.width;
                    image.height = canvas.height;

                    const context =
                        image.getContext("2d");

                    context.fillStyle =
                        getComputedStyle(document.body)
                            .getPropertyValue("--bg").trim()
                        || "#080b16";

                    context.fillRect(
                        0,
                        0,
                        image.width,
                        image.height
                    );

                    context.drawImage(canvas, 0, 0);

                    const link =
                        document.createElement("a");

                    const modelName =
                        document.getElementById("model-title")
                            .textContent.trim();

                    link.download =
                        "Math-Museum-" +
                        modelName.replace(/[\\/:*?"<>|]/g, "-") +
                        ".png";

                    link.href =
                        image.toDataURL("image/png");

                    link.click();

                    notify("3D модель суреті дайын");

                } catch (error) {

                    notify("Суретті сақтау мүмкін болмады");

                }
            }
        );

        // Automatic museum tour

        function nextExhibit() {

            const exhibits = Array.from(
                exhibitList.querySelectorAll("button")
            ).filter(button => !button.hidden);

            if (exhibits.length === 0) {

                stopTour();
                notify("Экспонат табылмады");
                return;

            }

            const currentIndex =
                exhibits.findIndex(button =>
                    button.classList.contains("active")
                );

            const nextIndex =
                (currentIndex + 1) % exhibits.length;

            exhibits[nextIndex].click();
        }

        function stopTour() {

            clearInterval(tourTimer);

            tourTimer = null;

            tourButton.textContent =
                "▶ Автоматты экскурсия";

            tourButton.classList.remove("active");
        }

        tourButton.addEventListener(
            "click",
            () => {

                if (tourTimer !== null) {

                    stopTour();

                    notify("Экскурсия тоқтатылды");

                    return;
                }

                searchInput.value = "";

                filterExhibits();

                tourButton.textContent =
                    "■ Экскурсияны тоқтату";

                tourButton.classList.add("active");

                notify("Автоматты экскурсия басталды");

                tourTimer = setInterval(
                    nextExhibit,
                    8000
                );

            }
        );

        document.querySelectorAll("[data-open]")
            .forEach(button => {

                button.addEventListener("click", () => {

                    stopTour();

                    searchInput.value = "";

                    filterExhibits();

                });

            });

        console.log(
            "MATH MUSEUM 3D: Premium features loaded"
        );
    }

    if (document.readyState === "loading") {

        document.addEventListener(
            "DOMContentLoaded",
            initPremiumFeatures
        );

    } else {

        initPremiumFeatures();

    }

})();


// ======================================
// MATHEMATICAL CALCULATOR MODULE
// ======================================

(function () {

    "use strict";

    function initMathCalculator() {

        const tabs = document.querySelectorAll(".calc-tab");
        const fields = document.getElementById("calc-fields");
        const title = document.getElementById("calc-title");
        const result = document.getElementById("calc-result");
        const explanation = document.getElementById("calc-explanation");
        const visual = document.getElementById("calc-visual");

        const calculateButton =
            document.getElementById("calculate-button");

        const resetButton =
            document.getElementById("calc-reset");

        let currentCalculator = "poly";

        const PI = Math.PI;

        // Number formatting

        function format(number) {

            return Number(number.toFixed(4)).toString();

        }

        // Input field generator

        function inputField(id, label, value) {

            return `
                <div class="calc-field">

                    <label for="${id}">
                        ${label}
                    </label>

                    <input
                        type="number"
                        id="${id}"
                        value="${value}"
                        step="any"
                    >

                </div>
            `;
        }

        function getNumber(id) {

            const input = document.getElementById(id);

            if (!input || input.value.trim() === "") {

                throw new Error(
                    "Барлық параметрлерді енгізіңіз."
                );

            }

            const value = Number(input.value);

            if (!Number.isFinite(value)) {

                throw new Error(
                    "Дұрыс сан енгізіңіз."
                );

            }

            return value;
        }

        function positive(id) {

            const value = getNumber(id);

            if (value <= 0) {

                throw new Error(
                    "Өлшемдер нөлден үлкен болуы керек."
                );

            }

            return value;
        }

        // Result generator

        function resultItem(label, value) {

            return `
                <div class="calc-result-item">
                    <span>${label}</span>
                    <strong>${value}</strong>
                </div>
            `;
        }

        function setVisual(formula) {

            visual.innerHTML = `
                <div class="calc-symbol">
                    ${formula}
                </div>
            `;
        }

        function clearResult() {

            result.innerHTML = `
                <p>
                    Параметрлерді енгізіп,
                    есептеу батырмасын басыңыз.
                </p>
            `;

            explanation.innerHTML = "";
        }

        // ==================================
        // POLYHEDRA
        // ==================================

        function renderPoly() {

            title.textContent =
                "Көпжақтар калькуляторы";

            fields.innerHTML = `

                <div class="calc-field">

                    <label for="poly-shape">
                        Геометриялық дене
                    </label>

                    <select id="poly-shape">

                        <option value="cube">
                            Куб (гексаэдр)
                        </option>

                        <option value="tetra">
                            Дұрыс тетраэдр
                        </option>

                        <option value="octa">
                            Дұрыс октаэдр
                        </option>

                    </select>

                </div>

                ${inputField(
                    "poly-edge",
                    "Қырының ұзындығы (a)",
                    5
                )}

            `;

            setVisual("V = a³");

            document.getElementById("poly-shape")
                .addEventListener("change", calculate);
        }

        function calculatePoly() {

            const shape =
                document.getElementById("poly-shape").value;

            const a = positive("poly-edge");

            let volume;
            let area;
            let volumeFormula;
            let areaFormula;

            if (shape === "cube") {

                volume = a ** 3;
                area = 6 * a ** 2;

                volumeFormula = "a³";
                areaFormula = "6a²";

            } else if (shape === "tetra") {

                volume =
                    Math.sqrt(2) * a ** 3 / 12;

                area =
                    Math.sqrt(3) * a ** 2;

                volumeFormula = "a³√2 / 12";
                areaFormula = "a²√3";

            } else {

                volume =
                    Math.sqrt(2) * a ** 3 / 3;

                area =
                    2 * Math.sqrt(3) * a ** 2;

                volumeFormula = "a³√2 / 3";
                areaFormula = "2a²√3";

            }

            setVisual("V = " + volumeFormula);

            result.innerHTML =
                resultItem(
                    "Көлемі (V)",
                    format(volume) + " бірлік³"
                ) +
                resultItem(
                    "Толық бетінің ауданы (S)",
                    format(area) + " бірлік²"
                );

            explanation.innerHTML = `
                <h4>Есептеу жолы</h4>

                Қыры: a = ${format(a)}<br>

                V = ${volumeFormula}
                  = ${format(volume)}<br>

                S = ${areaFormula}
                  = ${format(area)}
            `;
        }

        // ==================================
        // SOLIDS OF REVOLUTION
        // ==================================

        function renderRevolution() {

            title.textContent =
                "Айналу денелері калькуляторы";

            fields.innerHTML = `

                <div class="calc-field">

                    <label for="rev-shape">
                        Геометриялық дене
                    </label>

                    <select id="rev-shape">

                        <option value="cylinder">
                            Цилиндр
                        </option>

                        <option value="cone">
                            Конус
                        </option>

                        <option value="sphere">
                            Шар
                        </option>

                    </select>

                </div>

                ${inputField(
                    "rev-radius",
                    "Радиусы (r)",
                    3
                )}

                <div id="rev-height-wrapper">

                    ${inputField(
                        "rev-height",
                        "Биіктігі (h)",
                        5
                    )}

                </div>
            `;

            setVisual("V = πr²h");

            document.getElementById("rev-shape")
                .addEventListener("change", function () {

                    document.getElementById(
                        "rev-height-wrapper"
                    ).hidden = this.value === "sphere";

                    calculate();
                });
        }

        function calculateRevolution() {

            const shape =
                document.getElementById("rev-shape").value;

            const r = positive("rev-radius");

            const h = shape === "sphere"
                ? 0
                : positive("rev-height");

            let volume;
            let area;
            let formula;
            let areaFormula;

            if (shape === "cylinder") {

                volume = PI * r ** 2 * h;

                area = 2 * PI * r * (r + h);

                formula = "πr²h";
                areaFormula = "2πr(r + h)";

            } else if (shape === "cone") {

                const l = Math.sqrt(r ** 2 + h ** 2);

                volume = PI * r ** 2 * h / 3;

                area = PI * r * (r + l);

                formula = "πr²h / 3";
                areaFormula = "πr(r + √(r² + h²))";

            } else {

                volume = 4 * PI * r ** 3 / 3;

                area = 4 * PI * r ** 2;

                formula = "4πr³ / 3";
                areaFormula = "4πr²";

            }

            setVisual("V = " + formula);

            result.innerHTML =
                resultItem(
                    "Көлемі",
                    format(volume) + " бірлік³"
                ) +
                resultItem(
                    "Толық бетінің ауданы",
                    format(area) + " бірлік²"
                );

            explanation.innerHTML = `
                <h4>Есептеу жолы</h4>

                Радиус: r = ${format(r)}<br>

                ${shape !== "sphere"
                    ? `Биіктік: h = ${format(h)}<br>`
                    : ""}

                V = ${formula}
                  = ${format(volume)}<br>

                S = ${areaFormula}
                  = ${format(area)}
            `;
        }

        // ==================================
        // VECTOR CALCULATOR
        // ==================================

        function renderVector() {

            title.textContent =
                "Векторлық калькулятор";

            fields.innerHTML = `

                <div class="calc-field">

                    <label>А векторы (x, y, z)</label>

                    <div class="calc-vector-row">

                        <input type="number"
                               id="ax" value="1"
                               step="any" aria-label="Ax">

                        <input type="number"
                               id="ay" value="2"
                               step="any" aria-label="Ay">

                        <input type="number"
                               id="az" value="3"
                               step="any" aria-label="Az">

                    </div>

                </div>

                <div class="calc-field">

                    <label>B векторы (x, y, z)</label>

                    <div class="calc-vector-row">

                        <input type="number"
                               id="bx" value="4"
                               step="any" aria-label="Bx">

                        <input type="number"
                               id="by" value="5"
                               step="any" aria-label="By">

                        <input type="number"
                               id="bz" value="6"
                               step="any" aria-label="Bz">

                    </div>

                </div>

            `;

            setVisual("A⃗ + B⃗");
        }

        function calculateVector() {

            const ax = getNumber("ax");
            const ay = getNumber("ay");
            const az = getNumber("az");

            const bx = getNumber("bx");
            const by = getNumber("by");
            const bz = getNumber("bz");

            const sum = [
                ax + bx,
                ay + by,
                az + bz
            ];

            const difference = [
                ax - bx,
                ay - by,
                az - bz
            ];

            const lengthA =
                Math.hypot(ax, ay, az);

            const lengthB =
                Math.hypot(bx, by, bz);

            const dot =
                ax * bx + ay * by + az * bz;

            const cross = [
                ay * bz - az * by,
                az * bx - ax * bz,
                ax * by - ay * bx
            ];

            let angle = "Анықталмаған";

            if (lengthA > 0 && lengthB > 0) {

                const cosine = Math.max(
                    -1,
                    Math.min(
                        1,
                        dot / (lengthA * lengthB)
                    )
                );

                angle = format(
                    Math.acos(cosine) * 180 / PI
                ) + "°";

            }

            function vectorText(vector) {

                return "(" +
                    vector.map(format).join("; ") +
                    ")";
            }

            setVisual("A⃗ · B⃗ = " + format(dot));

            result.innerHTML =
                resultItem(
                    "A + B",
                    vectorText(sum)
                ) +
                resultItem(
                    "A − B",
                    vectorText(difference)
                ) +
                resultItem(
                    "|A| ұзындығы",
                    format(lengthA)
                ) +
                resultItem(
                    "|B| ұзындығы",
                    format(lengthB)
                ) +
                resultItem(
                    "Скалярлық көбейтінді",
                    format(dot)
                ) +
                resultItem(
                    "Векторлық көбейтінді",
                    vectorText(cross)
                ) +
                resultItem(
                    "Арасындағы бұрыш",
                    angle
                );

            explanation.innerHTML = `
                <h4>Қолданылған формулалар</h4>

                |A| = √(Ax² + Ay² + Az²)<br>

                A · B = AxBx + AyBy + AzBz<br>

                A × B = (
                    AyBz − AzBy;
                    AzBx − AxBz;
                    AxBy − AyBx
                )<br>

                cos θ = (A · B) / (|A| · |B|)
            `;
        }

        // ==================================
        // INTEGRAL CALCULATOR
        // ==================================

        function renderIntegral() {

            title.textContent =
                "Интеграл арқылы көлем есептеу";

            fields.innerHTML = `

                <div class="calc-field">

                    <label for="integral-function">
                        Функция f(x)
                    </label>

                    <select id="integral-function">

                        <option value="linear">
                            f(x) = x
                        </option>

                        <option value="quadratic">
                            f(x) = x²
                        </option>

                        <option value="sqrt">
                            f(x) = √x
                        </option>

                        <option value="sin">
                            f(x) = sin(x)
                        </option>

                        <option value="constant">
                            f(x) = 2
                        </option>

                    </select>

                </div>

                ${inputField(
                    "integral-a",
                    "Төменгі шекара (a)",
                    0
                )}

                ${inputField(
                    "integral-b",
                    "Жоғарғы шекара (b)",
                    3
                )}

            `;

            setVisual("V = π ∫ f(x)² dx");

            document.getElementById("integral-function")
                .addEventListener("change", calculate);
        }

        function calculateIntegral() {

            const type =
                document.getElementById(
                    "integral-function"
                ).value;

            const a = getNumber("integral-a");
            const b = getNumber("integral-b");

            if (b <= a) {

                throw new Error(
                    "Жоғарғы шекара төменгі шекарадан үлкен болуы керек."
                );

            }

            if (type === "sqrt" && a < 0) {

                throw new Error(
                    "√x функциясы үшін a ≥ 0 болуы керек."
                );

            }

            let f;
            let primitive;
            let functionName;
            let primitiveName;

            if (type === "linear") {

                f = x => x;
                primitive = x => x ** 3 / 3;

                functionName = "x";
                primitiveName = "x³ / 3";

            } else if (type === "quadratic") {

                f = x => x ** 2;
                primitive = x => x ** 5 / 5;

                functionName = "x²";
                primitiveName = "x⁵ / 5";

            } else if (type === "sqrt") {

                f = x => Math.sqrt(x);
                primitive = x => x ** 2 / 2;

                functionName = "√x";
                primitiveName = "x² / 2";

            } else if (type === "sin") {

                f = x => Math.sin(x);

                primitive = x =>
                    x / 2 - Math.sin(2 * x) / 4;

                functionName = "sin(x)";
                primitiveName = "x/2 − sin(2x)/4";

            } else {

                f = () => 2;
                primitive = x => 4 * x;

                functionName = "2";
                primitiveName = "4x";

            }

            // Simpson numerical integration

            const n = 1000;
            const h = (b - a) / n;

            let sum = f(a) ** 2 + f(b) ** 2;

            for (let i = 1; i < n; i++) {

                const x = a + i * h;

                sum += (i % 2 === 0 ? 2 : 4)
                    * f(x) ** 2;

            }

            const numericalVolume =
                PI * h * sum / 3;

            // Analytical integration

            const exactVolume =
                PI * (primitive(b) - primitive(a));

            const error = Math.abs(
                exactVolume - numericalVolume
            );

            setVisual("V = π ∫ (" + functionName + ")² dx");

            result.innerHTML =
                resultItem(
                    "Аналитикалық көлем",
                    format(exactVolume)
                ) +
                resultItem(
                    "Симпсон әдісі",
                    format(numericalVolume)
                ) +
                resultItem(
                    "Абсолюттік айырма",
                    error.toExponential(3)
                ) +
                resultItem(
                    "Бөліктер саны",
                    n
                );

            explanation.innerHTML = `
                <h4>Интегралды есептеу</h4>

                f(x) = ${functionName}<br>

                Интеграл шекаралары:
                [${format(a)}; ${format(b)}]<br>

                V = π ∫ f(x)² dx<br>

                F(x) = ${primitiveName}<br>

                V = π(F(b) − F(a))<br>

                V = ${format(exactVolume)} бірлік³<br>

                <br>

                Сандық есептеу үшін Симпсон әдісі
                қолданылды. Айналу осі — Ox.
                Тригонометриялық аргументтер
                радианмен өлшенеді.
            `;
        }

        // ==================================
        // CALCULATOR CONTROLLER
        // ==================================

        function calculate() {

            try {

                if (currentCalculator === "poly") {

                    calculatePoly();

                } else if (
                    currentCalculator === "revolution"
                ) {

                    calculateRevolution();

                } else if (
                    currentCalculator === "vector"
                ) {

                    calculateVector();

                } else {

                    calculateIntegral();

                }

            } catch (error) {

                result.innerHTML = "";

                const message =
                    document.createElement("p");

                message.className = "calc-error";
                message.textContent = error.message;

                result.appendChild(message);

                explanation.innerHTML = "";
            }
        }

        function renderCalculator() {

            clearResult();

            if (currentCalculator === "poly") {

                renderPoly();

            } else if (
                currentCalculator === "revolution"
            ) {

                renderRevolution();

            } else if (
                currentCalculator === "vector"
            ) {

                renderVector();

            } else {

                renderIntegral();

            }

            calculate();
        }

        tabs.forEach(tab => {

            tab.addEventListener("click", () => {

                tabs.forEach(item =>
                    item.classList.remove("active")
                );

                tab.classList.add("active");

                currentCalculator = tab.dataset.calc;

                renderCalculator();
            });
        });

        calculateButton.addEventListener(
            "click",
            calculate
        );

        resetButton.addEventListener(
            "click",
            renderCalculator
        );

        fields.addEventListener("keydown", event => {

            if (event.key === "Enter") {

                event.preventDefault();
                calculate();

            }
        });

        renderCalculator();

        console.log(
            "MATH MUSEUM 3D: Calculator loaded"
        );
    }

    if (document.readyState === "loading") {

        document.addEventListener(
            "DOMContentLoaded",
            initMathCalculator
        );

    } else {

        initMathCalculator();

    }

})();


// ======================================
// GEOGEBRA 3D INTEGRATION
// ======================================

(function () {

    "use strict";

    function initGeoGebra() {

        const container =
            document.getElementById("ggb-element");

        const status =
            document.getElementById("ggb-status");

        const commandInput =
            document.getElementById("ggb-command-input");

        const runButton =
            document.getElementById("ggb-run-command");

        const buttons =
            document.querySelectorAll("[data-ggb-model]");

        if (!container || !status ||
            !commandInput || !runButton) {
            return;
        }

        let api = null;

        const models = {

            cube: [
                "A = (0,0,0)",
                "B = (3,0,0)",
                "C = (3,3,0)",
                "Cube(A,B,C)"
            ],

            tetra: [
                "A = (0,0,0)",
                "B = (4,0,0)",
                "C = (2,2sqrt(3),0)",
                "Tetrahedron(A,B,C)"
            ],

            sphere: [
                "Sphere((0,0,0),3)"
            ],

            cylinder: [
                "Cylinder((0,0,0),(0,0,5),2)"
            ],

            cone: [
                "Cone((0,0,0),(0,0,5),3)"
            ],

            vectors: [
                "A = (0,0,0)",
                "B = (3,1,2)",
                "C = (1,3,1)",
                "u = Vector(A,B)",
                "v = Vector(A,C)",
                "w = u + v"
            ],

            integral: [
                "Surface(u,u*cos(v),u*sin(v),u,0,3,v,0,2*pi)",
                "Surface(3,u*cos(v),u*sin(v),u,0,3,v,0,2*pi)",
                "volume = 9*pi"
            ],

            clear: []

        };

        function setControls(enabled) {

            buttons.forEach(button => {
                button.disabled = !enabled;
            });

            runButton.disabled = !enabled;
        }

        setControls(false);

        function loadModel(name) {

            if (!api || !models[name]) {
                return;
            }

            try {

                api.reset();

                let success = true;

                models[name].forEach(command => {

                    if (!api.evalCommand(command)) {
                        success = false;
                    }

                });

                status.textContent = success
                    ? name === "clear"
                        ? "Зертхана тазаланды"
                        : "3D модель жүктелді"
                    : "Кейбір командалар орындалмады";

            } catch (error) {

                status.textContent =
                    "Модельді құру кезінде қате пайда болды";

                console.error(error);
            }
        }

        if (typeof GGBApplet === "undefined") {

            status.textContent =
                "GeoGebra жүктелмеді. Интернетті тексеріңіз.";

            return;
        }

        const parameters = {

            id: "museumGeoGebra",

            appName: "3d",

            width: Math.max(
                280,
                Math.floor(container.clientWidth)
            ),

            height: 500,

            showToolBar: true,

            showMenuBar: true,

            showAlgebraInput: true,

            showResetIcon: true,

            showFullscreenButton: true,

            enableShiftDragZoom: true,

            enableRightClick: true,

            language: "en",

            appletOnLoad: function (ggbApi) {

                api = ggbApi;

                setControls(true);

                loadModel("cube");

            }

        };

        try {

            const applet =
                new GGBApplet(parameters, true);

            applet.inject("ggb-element");

        } catch (error) {

            status.textContent =
                "GeoGebra зертханасын ашу мүмкін болмады.";

            console.error(error);
        }

        buttons.forEach(button => {

            button.addEventListener("click", () => {

                loadModel(button.dataset.ggbModel);

            });

        });

        function runCommand() {

            if (!api) {
                return;
            }

            const command = commandInput.value.trim();

            if (!command) {

                status.textContent =
                    "Математикалық команда енгізіңіз.";

                return;
            }

            try {

                const success =
                    api.evalCommand(command);

                status.textContent = success
                    ? "Команда сәтті орындалды"
                    : "Команданы тексеріңіз";

                if (success) {
                    commandInput.value = "";
                }

            } catch (error) {

                status.textContent =
                    "Команданы орындау мүмкін болмады.";

            }
        }

        runButton.addEventListener(
            "click",
            runCommand
        );

        commandInput.addEventListener(
            "keydown",
            event => {

                if (event.key === "Enter") {

                    event.preventDefault();
                    runCommand();

                }

            }
        );

        window.addEventListener("resize", () => {

            if (api &&
                typeof api.setSize === "function") {

                api.setSize(
                    Math.max(
                        280,
                        Math.floor(container.clientWidth)
                    ),
                    500
                );

            }

        });

        console.log(
            "MATH MUSEUM 3D: GeoGebra module loaded"
        );
    }

    if (document.readyState === "loading") {

        document.addEventListener(
            "DOMContentLoaded",
            initGeoGebra
        );

    } else {

        initGeoGebra();

    }

})();