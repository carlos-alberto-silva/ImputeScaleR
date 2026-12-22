// Shared drawing code of the README cover and the hexagon icon.
let sd=23;const R=()=>{sd=(sd*16807)%2147483647;return sd/2147483647},U=(a,b)=>a+(b-a)*R();
const pick=a=>a[Math.floor(R()*a.length)];
const DARK=['#0b5a1c','#0f6b22','#084a18','#17752b'],LIGHT=['#2fb53a','#45c944','#25a033'],BACK=['#3f8f55','#4c9d60','#378349'],STEM='#8a3b22';
// Viridis, the map palette used throughout; v from 0 (purple) to 1 (yellow).
const VIR=[[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[109,205,89],[180,222,44],[253,231,37]];
function vir(v,white=0){v=Math.max(0,Math.min(.9999,v))*9;const i=Math.floor(v),f=v-i;return 'rgb('+[0,1,2].map(k=>{const c=VIR[i][k]+(VIR[i+1][k]-VIR[i][k])*f;return Math.round(c+(255-c)*white)}).join()+')'}
function poly(g,p,f,s,w){g.beginPath();p.forEach((q,k)=>k?g.lineTo(...q):g.moveTo(...q));g.closePath();if(f){g.fillStyle=f;g.fill()}if(s){g.strokeStyle=s;g.lineWidth=w||1;g.lineJoin='round';g.stroke()}}
// Species of the example data (USDA symbols), with their own crown shapes.
const SP={PITA:{c:['#0b5a1c','#0f6b22','#17752b'],b:.4,w:.17},PIEL:{c:['#1d6b45','#2a7d52','#15593a'],b:.55,w:.15,up:1},PIPA2:{c:['#3f8a2c','#54a03a','#2f7422'],b:.5,w:.17,tuft:1},PICL:{c:['#5d8a35','#6f9a40','#4b7629'],b:.2,w:.2,up:1},
 TAAS:{c:['#7fae4a','#94bf5c','#6b9a3c'],b:.35,w:.085,stem:'#8d8478',butt:3},NYBI:{c:['#1f6e4e','#2c8560','#b5452e'],e:[.4,.13],stem:'#6d6257',butt:2.6},MAVI2:{c:['#5f9d7a','#86bd9c','#4a8767'],e:[.35,.12],stem:'#8a8378'},
 QUNI:{c:['#4d8b2b','#3d7722','#66a23b'],e:[.36,.2],stem:'#5f5045'},QULA3:{c:['#2f7030','#3f8540','#235a26'],e:[.34,.21],stem:'#5f5045'},QUVI:{c:['#3a6b2d','#4c803a','#2b5723'],e:[.3,.42],stem:'#54473d'},LIST2:{c:['#c9a227','#e0bb3a','#8aa632'],e:[.3,.22],cone:1,stem:'#7a6a5a'},ACRU:{c:['#c23b2a','#d9553a','#a52f24'],e:[.36,.17],stem:'#85796d'}};
// Broadleaf: forked branches under clusters of leaves; distant trees are simplified.
function leafy(g,x,y,h,o,det){const cy=y-h*(1+o.e[0])/2,ry=h*(1-o.e[0])/2,rx=h*o.e[1];g.strokeStyle=g.fillStyle=o.stem;const w=h*.016;g.lineCap='round';
 g.beginPath();g.moveTo(x-w*(o.butt||1.3),y);g.quadraticCurveTo(x-w*.8,y-h*.09,x-w*.6,y-h*.55);g.lineTo(x+w*.6,y-h*.55);g.quadraticCurveTo(x+w*.8,y-h*.09,x+w*(o.butt||1.3),y);g.fill();
 for(let k=0;k<(det?9:3);k++){const t=U(.25,.85),a=(k%2?1:-1)*rx*U(.4,.85),y0=cy+ry*(1-t*1.3);g.lineWidth=Math.max(.8,w*.6);g.beginPath();g.moveTo(x,y0);g.quadraticCurveTo(x+a*.4,y0-ry*.1,x+a,y0-ry*.4);g.stroke()}
 const n=det?95:9;for(let k=0;k<n;k++){const a=U(0,6.283),q=Math.sqrt(R())*.86,v=Math.sin(a)*q,f=o.cone?.5+.5*(v+1)/2*1.1:1,px=x+Math.cos(a)*q*rx*f,py=cy+v*ry*.93,r0=Math.min(rx,ry)*(det?.3:.46);
  if(!det){g.fillStyle=o.c[py>cy+ry*.2?0:Math.floor(R()*o.c.length)];g.beginPath();g.arc(px,py,r0,0,7);g.fill();continue}
  for(let z=0;z<24;z++){const b=U(0,6.283),d=Math.sqrt(R())*r0;g.fillStyle=o.c[Math.min(2,Math.floor(R()*3))];g.globalAlpha=.9;g.beginPath();g.ellipse(px+Math.cos(b)*d,py+Math.sin(b)*d*.8,h*.0085,h*.0052,U(0,3),0,7);g.fill()}g.globalAlpha=1}}
// Trees in the manner of the Stand Visualization System: branches are placed around the stem in
// three dimensions, projected with the tilt of the ground plate and drawn as lines, back to front.
const TILT=.32,hx=c=>[1,3,5].map(k=>parseInt(c.slice(k,k+2),16)),tone=(c,f)=>'rgb('+hx(c).map(v=>Math.round(f<0?v*(1+f):v+(255-v)*f)).join()+')';
function stem(g,x,y,h,w,c,butt){poly(g,[[x-w*(butt||1.25),y],[x-w*.85,y-h*.07],[x-w*.15,y-h],[x+w*.15,y-h],[x+w*.85,y-h*.07],[x+w*(butt||1.25),y]],c);poly(g,[[x+w*.15,y],[x+w*.1,y-h],[x+w*.15,y-h],[x+w*.85,y-h*.07],[x+w*(butt||1.25),y]],tone(c,-.35))}
function conifer(g,x,y,h,o,lod){
 const base=(o.b||.4)+U(-.05,.05),W=h*(o.w||.17)*U(.9,1.1),n=Math.round((lod?h/8.5:h/6)*(o.tuft?.55:1)),m=lod?8:5,B=[];
 for(let k=0;k<n;k++){const u=(k+U(0,.5))/n,off=U(0,6.28),L=W*(Math.pow(1-u,o.up?.62:.85)*(u<.12?.6+u*3.4:1)+.035);for(let i=0;i<m;i++){const a=off+i*6.283/m+U(-.2,.2);B.push([a,u,L*U(.78,1.15)])}}
 B.sort((p,q)=>Math.sin(p[0])-Math.sin(q[0])||q[1]-p[1]);let done=false;g.lineCap='round';
 for(const [a,u,l] of B){const ca=Math.cos(a),sa=Math.sin(a);if(sa>=0&&!done){stem(g,x,y,h*.985,Math.max(.55,h*.0085),o.stem||STEM,o.butt);done=true}
  const y0=y-h*(base+(1-base)*u*.985),dz=l*(o.up||o.tuft?.32+.5*u:-.3+.75*u),X=f=>x+ca*l*f,Y=f=>y0+sa*TILT*l*f-dz*f+(o.up?0:l*.1*f*f),c=tone(pick(o.c),.17*(-ca)+.13*sa+.1*u-.06);
  g.strokeStyle=c;g.lineWidth=lod?Math.max(1,h*.0036):Math.max(.8,h*.013);g.beginPath();g.moveTo(X(0),Y(0));g.lineTo(X(1),Y(1));g.stroke();
  if(o.tuft){const N=lod?17:5,t=lod?h*.043:h*.07;g.lineWidth=lod?Math.max(.9,h*.0025):.9;g.beginPath();for(const f of lod?[.6,1]:[1])for(let q=0;q<N;q++){const b=U(0,6.283);g.moveTo(X(f),Y(f));g.lineTo(X(f)+Math.cos(b)*t,Y(f)+Math.sin(b)*t*.85)}g.stroke()}
  else if(lod){g.lineWidth=Math.max(.8,h*.0024);g.beginPath();for(let q=1;q<=7;q++){const f=.12+q/8,t=l*(.36-.24*f)*U(.8,1.25);for(const v of [-1,1]){g.moveTo(X(f),Y(f));g.lineTo(X(f)+t*(ca*.62-v*sa*.78),Y(f)+t*TILT*(sa*.62+v*ca*.78)-dz/l*t*.6+t*.16)}}g.stroke()}}
 g.strokeStyle=tone(o.c[1],.1);g.lineWidth=lod?1.6:1;g.beginPath();g.moveTo(x,y-h*.95);g.lineTo(x,y-h);g.stroke()}
function broadleaf(g,x,y,h,o,lod){const cz=h*(1+o.e[0])/2,rz=h*(1-o.e[0])/2,rx=h*o.e[1],P=[];g.lineCap='round';
 const N=lod?62:12;for(let k=0;k<N;k++){const v=1-2*(k+.5)/N,a=k*2.4+U(-.3,.3),w=Math.sqrt(1-v*v)*(o.cone?1-.45*Math.max(0,v):1)*U(.55,1);P.push([Math.cos(a)*w*rx,Math.sin(a)*w*rx,cz+v*rz*U(.8,1)])}
 P.sort((p,q)=>p[1]-q[1]);stem(g,x,y,cz+rz*.55,Math.max(.6,h*.0125),o.stem,o.butt);g.strokeStyle=o.stem;
 for(const [a,b,c] of P){const z0=Math.max(h*o.e[0]*.8,c-Math.hypot(a,b)*.9);g.lineWidth=lod?Math.max(1,h*.0042):.7;g.beginPath();g.moveTo(x,y-z0);g.quadraticCurveTo(x+a*.45,y-z0-(c-z0)*.35,x+a,y+b*TILT-c);g.stroke()}
 for(const [a,b,c] of P){const n=lod?46:7,r=rx*(lod?.27:.4),sh=.2*(c-cz)/rz-.12*a/rx+.12*b/rx;for(let q=0;q<n;q++){const t=U(0,6.283),d=Math.sqrt(R())*r,px=x+a+Math.cos(t)*d,py=y+b*TILT-c+Math.sin(t)*d*.8,z=lod?h*.0125:Math.max(1.5,h*.045),e=U(0,3.14);g.strokeStyle=tone(pick(o.c),Math.max(-.5,Math.min(.45,sh+U(-.16,.16))));g.lineWidth=lod?h*.0056:Math.max(1.1,h*.03);g.beginPath();g.moveTo(px,py);g.lineTo(px+Math.cos(e)*z,py-Math.sin(e)*z*.6);g.stroke()}}}
function tree(g,sp,x,y,h,det){const o=SP[sp];o.e?broadleaf(g,x,y,h,o,det):conifer(g,x,y,h,o,det)}
// Standing dead tree, down log and range pole.
function snag(g,x,y,h){const c='#8f8a80';stem(g,x,y,h,h*.012,c);g.strokeStyle=c;for(let k=0;k<13;k++){const t=U(.35,.95),s=k%2?1:-1,l=h*.11*(1.2-t)*U(.6,1.5);g.lineWidth=Math.max(1,h*.005);g.beginPath();g.moveTo(x,y-h*t);g.lineTo(x+s*l,y-h*t-l*U(.1,.5));g.stroke()}}
function log(g,x,y,dx,dy,w){const n=Math.hypot(dx,dy),a=-dy/n*w,b=dx/n*w;poly(g,[[x-a,y-b],[x+a,y+b],[x+dx+a*.35,y+dy+b*.35],[x+dx-a*.35,y+dy-b*.35]],'#8b5a3c');poly(g,[[x,y],[x+a,y+b],[x+dx+a*.35,y+dy+b*.35],[x+dx,y+dy]],'#5f3b27');g.fillStyle='#d9b98c';g.beginPath();g.ellipse(x,y,w*.55,w,Math.atan2(dy,dx),0,7);g.fill();
 for(let k=0;k<16;k++){const f=.55+.45*k/16,s=k%2?1:-1,l=n*.13*(1.25-f);g.strokeStyle=pick(['#8a6a35','#6e7d3a','#a07c40']);g.lineWidth=1.5;for(let q=0;q<4;q++){g.beginPath();g.moveTo(x+dx*f,y+dy*f);g.lineTo(x+dx*f+l*U(.1,1),y+dy*f+s*l*U(.1,.7)-l*.25);g.stroke()}}}
function pole(g,x,y,h){for(let k=0;k<8;k++){g.fillStyle=k%2?'#ffffff':'#d3222a';g.fillRect(x-h*.012,y-h*(k+1)/8,h*.024,h/8+.5)}g.strokeStyle='#33204d';g.lineWidth=1;g.strokeRect(x-h*.012,y-h,h*.024,h)}
// Understory: saw palmetto fans, low shrubs and grass tufts.
function under(g,x,y,h){const k=R();if(k<.42){for(let f=0;f<7;f++){const a=-Math.PI*(.08+.84*f/6),px=x+Math.cos(a)*h*.55,py=y+Math.sin(a)*h*.6;g.strokeStyle='#5c7a3a';g.lineWidth=1.2;g.beginPath();g.moveTo(x,y);g.lineTo(px,py);g.stroke();for(let z=-3;z<=3;z++){const b=a+z*.3;g.strokeStyle=pick(['#5f9a3f','#78b04e','#4a8233']);g.lineWidth=2;g.beginPath();g.moveTo(px,py);g.lineTo(px+Math.cos(b)*h*.42,py+Math.sin(b)*h*.42);g.stroke()}}}
 else if(k<.78){const c=pick([['#3c7d3a','#5a9b4c'],['#6b8f2f','#8fb045'],['#2f6b45','#4b8a5e']]);for(let z=0;z<70;z++){const a=U(-Math.PI,0),d=Math.sqrt(R());g.fillStyle=pick(c);g.beginPath();g.ellipse(x+Math.cos(a)*d*h*.6,y+Math.sin(a)*d*h*.75,3.4,2.2,U(0,3),0,7);g.fill()}}
 else for(let z=0;z<26;z++){const a=-Math.PI/2+U(-.8,.8);g.strokeStyle=pick(['#b9a94a','#9fb04f','#d0bd62']);g.lineWidth=1.4;g.beginPath();g.moveTo(x,y);g.quadraticCurveTo(x+Math.cos(a)*h*.4,y+Math.sin(a)*h*.6,x+Math.cos(a)*h*.8,y+Math.sin(a)*h*.7);g.stroke()}}
// Which species share a site: 0 dry sand, 1 flatwoods, 2 moist slope, 3 swamp.
const SITE=[['PIPA2','PIPA2','PICL','PICL','QUVI'],['PIEL','PIEL','PIEL','PITA','PIPA2'],['PITA','PITA','PIEL','LIST2','QUNI','QULA3','ACRU'],['TAAS','TAAS','NYBI','NYBI','MAVI2','PIEL']];
// Line-drawn conifer: a stem and whorls of branches carrying twigs.
function pine(g,x,y,h,cols,det,o={}){
 const base=o.b?o.b+U(-.06,.06):U(.24,.42),n=Math.round((det?h/9.5:Math.max(7,h/4.5))*(o.tuft?.42:1)),W=h*(o.w||.17)*U(.9,1.1);
 g.lineCap='round';if(o.butt){g.fillStyle=o.stem;poly(g,[[x-h*.03,y],[x-h*.009,y-h*.13],[x+h*.009,y-h*.13],[x+h*.03,y]],o.stem)}g.strokeStyle=o.stem||STEM;g.lineWidth=Math.max(1,h*.013);g.beginPath();g.moveTo(x,y);g.lineTo(x,y-h*.97);g.stroke();
 for(let k=0;k<n;k++){const u=k/(n-1),yy=y-h*(base+(1-base)*u*.985),L=W*(Math.pow(1-u,.8)*(u<.1?.65+u*3.5:1)+.03);
  for(const s of [-1,1]){const l=L*U(.75,1.15),dy=l*U(.12,.34)*(u>.85||o.up||o.tuft?-1:1),x1=x+s*l,y1=yy+dy;g.strokeStyle=pick(cols);g.lineWidth=det?Math.max(1.1,h*.0048):Math.max(.9,h*.017);
   g.beginPath();g.moveTo(x,yy);g.lineTo(x1,y1);g.stroke();
   if(o.tuft){const N=det?22:7,t=det?h*.05:h*.09;for(const f of det?[.55,1]:[1])for(let q=0;q<N;q++){const a=U(0,6.283);g.strokeStyle=pick(cols);g.lineWidth=det?Math.max(1,h*.0034):1;g.beginPath();g.moveTo(x+s*l*f,yy+dy*f);g.lineTo(x+s*l*f+Math.cos(a)*t,yy+dy*f+Math.sin(a)*t*.8);g.stroke()}}
   else if(det)for(let q=1;q<=6;q++){const f=q/6.4,a=x+s*l*f,b=yy+dy*f,t=l*(.34-.2*f)*U(.8,1.3);g.lineWidth=Math.max(.9,h*.0032);for(const v of [-1,1]){g.beginPath();g.moveTo(a,b);g.lineTo(a+s*t*.9,b+v*t*.55+t*.12);g.stroke()}}}}
 g.strokeStyle=cols[0];g.beginPath();g.moveTo(x,y-h*.95);g.lineTo(x,y-h);g.stroke()}
const relief=(i,j)=>15*Math.sin(i*.55+.4)+12*Math.cos(j*.6+i*.15)+8*Math.sin((i+j)*.35);
// Landscape of n x n cells centred on (cx, cy); returns the outline of the marked cell.
function landscape(g,cx,cy,n,tw,th,z,mark,treeH){
 const P=(i,j)=>[cx+(i-j)*tw/2,cy+(i+j-n)*th/2-relief(i*14/n,j*14/n)*z];let out;
 const den=(i,j)=>.5+.32*Math.sin(i*.8*14/n+1)+.3*Math.cos(j*.7*14/n-i*.3);const T=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)T.push([i,j]);T.sort((a,b)=>a[0]+a[1]-b[0]-b[1]||a[0]-b[0]);
 const D=tw*.32;for(let k=0;k<n;k++){const a=P(k,n),b=P(k+1,n);poly(g,[a,b,[b[0],b[1]+D],[a[0],a[1]+D]],'#5b4a72');const c=P(n,k),d=P(n,k+1);poly(g,[c,d,[d[0],d[1]+D],[c[0],c[1]+D]],'#43325c')}
 for(const [i,j] of T){const d=den(i,j),c=[P(i,j),P(i+1,j),P(i+1,j+1),P(i,j+1)];poly(g,c,vir(.86-.52*Math.max(0,Math.min(1,d))+.05*Math.sin(i*7+j*3),.28),'#ffffffd0',1.6)}
 for(const [i,j] of T){const d=den(i,j),me=i==mark[0]&&j==mark[1];const m=me?7:Math.max(0,Math.round(d*7));const L=[];for(let k=0;k<m;k++)L.push([U(.12,.88),U(.12,.88)]);L.sort((a,b)=>a[0]+a[1]-b[0]-b[1]);
  const wet=.5+.5*Math.sin(i*.42*14/n+.4)*Math.cos(j*.36*14/n+.9)+U(-.08,.08),site=SITE[me?2:wet<.3?0:wet<.55?1:wet<.76?2:3];for(const [a,b] of L){const p=P(i+a,j+b),k=pick(site);tree(g,k,p[0],p[1],treeH*U(.8,1.2)*(.85+.3*d)*(k=='PICL'?.72:k=='QUVI'?.62:SP[k].e?.85:1),false)}
  if(me)out=[P(i,j),P(i+1,j),P(i+1,j+1),P(i,j+1)]}
 poly(g,out,null,'#44015a',tw*.15);poly(g,out,'#fde72555','#fde725',tw*.08);return out}
// One enlarged cell as an SVS plot: gridded plate, range poles, trees, a snag and down logs.
function plate(g,cx,cy,w,h,cells){const c=[[cx,cy-h],[cx+w,cy],[cx,cy+h],[cx-w,cy]],D=w*.085,Q=(a,b)=>[cx+(a-b)*w,cy+(a+b-1)*h];
 poly(g,[c[3],c[2],[c[2][0],c[2][1]+D],[c[3][0],c[3][1]+D]],'#5b4a72');poly(g,[c[2],c[1],[c[1][0],c[1][1]+D],[c[2][0],c[2][1]+D]],'#43325c');
 for(let i=0;i<cells;i++)for(let j=0;j<cells;j++)poly(g,[Q(i/cells,j/cells),Q((i+1)/cells,j/cells),Q((i+1)/cells,(j+1)/cells),Q(i/cells,(j+1)/cells)],(i+j)%2?'#d5dfb4':'#c8d5a3','#ffffff',Math.max(1.5,w*.005));poly(g,c,null,ACCENT,w*.022);return [c,Q]}
function plot(g,cx,cy,w,h,H,n){const [c,Q]=plate(g,cx,cy,w,h,6),T=[];let guard=0;
 while(T.length<n&&guard++<20000){const a=U(.07,.93),b=U(.07,.93);if(T.every(t=>Math.hypot(t[0]-a,t[1]-b)>.72/Math.sqrt(n)&&Math.abs((t[0]-t[1])-(a-b))>.045))T.push([a,b])}
 T.sort((a,b)=>a[0]+a[1]-b[0]-b[1]);const cast=['PIEL','PITA','PIPA2','QUNI','PIEL','LIST2','PITA','TAAS','ACRU','PIPA2','PITA','NYBI','PIEL','QULA3','PIPA2','snag'];T.forEach((t,k)=>t[2]=cast[k*7%cast.length]);
 for(let k=0;k<n*3;k++)T.push([U(.04,.96),U(.04,.96),'under']);for(let k=0;k<5;k++)T.push([U(.08,.92),U(.3,.92),'young']);T.push([.02,.02,'pole'],[.02,.98,'pole'],[.98,.02,'pole']);T.sort((a,b)=>a[0]+a[1]-b[0]-b[1]);
 for(const [a,b,k] of T){const [x,y]=Q(a,b);if(k=='under'||k=='young'||k=='pole')continue;g.fillStyle='#33501f2e';g.beginPath();g.ellipse(x+H*.045,y+H*.006,H*.1,H*.024,.12,0,7);g.fill()}
 {const [x,y]=Q(.60,.93),[X,Y]=Q(.97,.72);log(g,x,y,X-x,Y-y,H*.0125);const [p,q]=Q(.10,.66),[r,s]=Q(.36,.84);log(g,p,q,r-p,s-q,H*.010)}
 for(const [a,b,k] of T){const [x,y]=Q(a,b);if(k=='under')under(g,x,y,H*U(.04,.068));else if(k=='young')tree(g,pick(['PITA','PIEL']),x,y,H*U(.13,.22),true);else if(k=='pole')pole(g,x,y,H*.24);else if(k=='snag')snag(g,x,y,H*.55);else tree(g,k,x,y,H*(SP[k].e?U(.5,.68):k=='TAAS'?U(.7,.8):U(.8,1)),true)}return c}
function satellite(g,x,y,k,flat){g.save();g.translate(x,y);g.scale(k,k);g.rotate(-.12);g.lineJoin='round';
 // ICESat-2: box-shaped bus with the ATLAS telescope below and a single solar array.
 const e=flat?'#2a0a45':'#1d2a4a';g.strokeStyle=flat?'#fff':'#8e98a7';g.lineWidth=5;g.beginPath();g.moveTo(-60,-4);g.lineTo(-34,-4);g.stroke();
 for(let i=0;i<4;i++){g.fillStyle=flat?'#ffffff':'#27479a';g.fillRect(-32+i*46,-22,43,36);g.strokeStyle=flat?'#6fa0b8':'#b8ccff';g.lineWidth=flat?3:1.3;for(const a of flat?[.5]:[.25,.5,.75]){g.beginPath();g.moveTo(-32+i*46+43*a,-22);g.lineTo(-32+i*46+43*a,14);g.stroke()}g.beginPath();g.moveTo(-32+i*46,-4);g.lineTo(11+i*46,-4);g.stroke()}
 poly(g,[[-124,-34],[-62,-34],[-62,26],[-124,26]],flat?'#fff':'#c3cad4',e,flat?0.1:2);poly(g,[[-124,-34],[-110,-46],[-48,-46],[-62,-34]],flat?'#dfe9f2':'#dfe4ea',e,flat?0.1:1.5);poly(g,[[-62,-34],[-48,-46],[-48,14],[-62,26]],flat?'#a9bdd0':'#8792a3',e,flat?0.1:1.5);g.fillStyle=flat?'#31688e':'#fde725';g.fillRect(-114,-22,28,34);
 poly(g,[[-108,26],[-78,26],[-82,42],[-104,42]],flat?'#dfe9f2':'#3b4656');g.restore();return [x+k*(-93*Math.cos(.12)+42*Math.sin(.12)),y+k*(93*Math.sin(.12)+42*Math.cos(.12))]}
// Flat understory symbols.
function shrub(g,x,y,h,c){g.fillStyle=c;for(const [a,b,r] of [[-.45,.3,.32],[.45,.28,.3],[0,.5,.42]]){g.beginPath();g.arc(x+a*h,y-b*h,r*h,0,7);g.fill()}g.fillRect(x-h*.62,y-h*.3,h*1.24,h*.3)}
function fan(g,x,y,h,c){g.strokeStyle=c;g.lineCap='round';g.lineWidth=h*.13;for(let k=0;k<7;k++){const a=-Math.PI*(.06+.88*k/6);g.beginPath();g.moveTo(x,y);g.lineTo(x+Math.cos(a)*h,y+Math.sin(a)*h);g.stroke()}}
// Package name: one plain typeface, with the R in the accent colour.
const ACCENT='#fde725';
function title(g,x,y,size,ink,center){g.font='700 '+size+'px "Segoe UI", Arial';g.textAlign='left';const a='ImputeScale',w=g.measureText(a).width,r=g.measureText('R').width;if(center)x-=(w+r)/2;g.fillStyle=ink;g.fillText(a,x,y);g.fillStyle=ACCENT;g.fillText('R',x+w,y);return w+r}
// Flat pine symbol: stem and drooping tiers.
function symbol(g,x,y,h,leaf,stem){g.fillStyle=stem;g.fillRect(x-h*.022,y-h*.34,h*.044,h*.34);g.fillStyle=leaf;for(let k=0;k<5;k++){const b=y-h*(.2+k*.145),w=h*(.235-k*.037),t=b-h*(.25-k*.008);g.beginPath();g.moveTo(x,t);g.quadraticCurveTo(x+w*.35,b-h*.07,x+w,b);g.quadraticCurveTo(x+w*.45,b-h*.012,x,b-h*.035);g.quadraticCurveTo(x-w*.45,b-h*.012,x-w,b);g.quadraticCurveTo(x-w*.35,b-h*.07,x,t);g.fill()}}
// Flat symbols of other growth forms: oak, longleaf pine and cypress.
function oak(g,x,y,h,leaf,stem){g.strokeStyle=stem;g.lineCap='round';for(const [a,b,c] of [[0,-.5,.05],[-.17,-.52,.026],[.17,-.54,.026]]){g.lineWidth=h*c;g.beginPath();g.moveTo(x,y-(a?h*.24:0));g.lineTo(x+a*h,y+b*h);g.stroke()}g.fillStyle=leaf;for(const [a,b,r] of [[-.2,.5,.15],[.2,.51,.15],[-.12,.68,.17],[.13,.69,.17],[0,.8,.16],[0,.58,.16]]){g.beginPath();g.arc(x+a*h,y-b*h,r*h,0,7);g.fill()}}
function cypress(g,x,y,h,leaf,stem){poly(g,[[x-h*.06,y],[x-h*.018,y-h*.18],[x-h*.018,y-h*.4],[x+h*.018,y-h*.4],[x+h*.018,y-h*.18],[x+h*.06,y]],stem);g.fillStyle=leaf;g.beginPath();g.moveTo(x,y-h);g.bezierCurveTo(x+h*.09,y-h*.86,x+h*.15,y-h*.5,x+h*.12,y-h*.3);g.quadraticCurveTo(x,y-h*.24,x-h*.12,y-h*.3);g.bezierCurveTo(x-h*.15,y-h*.5,x-h*.09,y-h*.86,x,y-h);g.fill()}
