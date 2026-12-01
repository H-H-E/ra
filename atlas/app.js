'use strict';
const data=JSON.parse(document.getElementById('data').textContent);
const $=id=>document.getElementById(id);
const NS='http://www.w3.org/2000/svg';
const bg='#100d17', amber='#ffc082',violet='#ad96df', muted='#b4a6b6';
const grids=Object.keys(data.tracks);
let selected=grids[grids.length-1],polar=true,playing=false,pencil=null,frame=0,clock=0;
const tracks={};
for(const [name,g] of Object.entries(data.tracks)){
  const bytes=Uint8Array.from(atob(g.y),c=>c.charCodeAt(0));
  const view=new DataView(bytes.buffer);
  tracks[name]=Array.from({length:g.n},(_,i)=>Array.from({length:g.samples},(_,k)=>view.getInt16(2*(i*g.samples+k),true)/1000));
  const op=document.createElement('option');op.value=name;op.textContent=g.shape.join(' × ');$('mesh').append(op);
}
$('mesh').value=selected;
function node(parent,tag,attrs={},text){
  const n=document.createElementNS(NS,tag);
  for(const [key,value] of Object.entries(attrs))n.setAttribute(key,value);
  if(text!==undefined)n.textContent=text;
  parent.append(n);return n;
}
function txt(parent,x,y,text,size=10,fill=muted,anchor='start'){return node(parent,'text',{x,y,fill,'font-size':size,'font-family':'monospace','text-anchor':anchor},text);}
function line(p,x1,y1,x2,y2,stroke,width=1,extra={}){return node(p,'line',{x1,y1,x2,y2,stroke,'stroke-width':width,...extra});}
function path(p,d,stroke,width=1,extra={}){return node(p,'path',{d,stroke,fill:'none','stroke-width':width,...extra});}
function point(z,y){
  if(!polar)return [53+z*82.5,319-(y+.18)*54];
  const a=(135+45*z)*Math.PI/180,r=100+17.5*y;
  return [311+r*Math.cos(a),187+r*Math.sin(a)];
}
function coords(list){return list.map((p,i)=>(i?'L':'M')+p[0].toFixed(2)+','+p[1].toFixed(2)).join('');}
function arc(y,lo=0,hi=6){return coords(Array.from({length:97},(_,i)=>point(lo+(hi-lo)*i/96,y)));}
function defs(s){
  const d=node(s,'defs');
  function radial(id,stops){const g=node(d,'radialGradient',{id});for(const [o,c,a] of stops)node(g,'stop',{offset:o,'stop-color':c,'stop-opacity':a});}
  radial('aura',[[0,'#d65330',.46],[.48,'#bc3829',.22],[.72,'#7b3439',.14],[1,'#793b40',0]]);
  radial('limb',[[0,'#301320',0],[.72,'#391822',0],[.96,'#7c2630',.28],[1,'#ffe1a3',.63]]);
  node(node(d,'clipPath',{id:'diskclip'}),'circle',{cx:311,cy:187,r:73});
}
function drawField(){
  const s=$('field');s.replaceChildren();defs(s);
  node(s,'title',{},'Magnetic field trajectories · '+data.tracks[selected].shape.join(' × '));
  node(s,'desc',{},'Each path is one of 225 field lines. Gold denotes arrival in the receiver. The solar disk is an illustration.');
  node(s,'rect',{width:620,height:385,fill:bg,rx:12});
  if(polar){
    node(s,'circle',{cx:311,cy:187,r:182,fill:'url(#aura)'});
    // Star grains sit outside the data rings. They are decorative and deterministic.
    for(let i=0;i<94;i++){
      const x=(i*217.23+33)%606+7,y=(i*i*1.619+43)%357+11;
      if(Math.hypot(x-311,y-187)<173)continue;
      node(s,'circle',{cx:x,cy:y,r:i%7===0?.8:.45,fill:'#e5d3be',opacity:i%4===0?.48:.24});
    }
    for(let i=0;i<=60;i++){
      const z=i/10,a=point(z,4.90),b=point(z,i%10===0?5.32:5.05);
      line(s,...a,...b,i%10===0?'#a78278':'#5a4752',i%10===0?1.3:.7);
      if(i%10===0){
        const q=point(z,5.65);txt(s,q[0],q[1]+3,i===0?'z 0':i===60?'z 6':String(i/10),9,'#d2b9ae','middle');
      }
    }
    for(const y of [0,1,2,3,4])path(s,arc(y),'#443443',.65,{'stroke-dasharray':'2 5'});
    node(s,'image',{href:DISK,x:238,y:114,width:146,height:146,'clip-path':'url(#diskclip)'});
    node(s,'circle',{cx:311,cy:187,r:73,fill:'url(#limb)',stroke:'#f5a66c','stroke-width':1.2});
    node(s,'circle',{cx:311,cy:187,r:76,fill:'none',stroke:'#c86842','stroke-opacity':.36,'stroke-width':.7});
    // A radial ruler sits in the unplotted sector and reads the second coordinate.
    const rulerX=311;
    line(s,rulerX,287,rulerX,357,'#5e4855',.8);
    for(const y of [0,2,4]){
      const py=287+17.5*y;line(s,rulerX-3,py,rulerX+3,py,'#ac8b89',.9);
      txt(s,rulerX+7,py+3,String(y),9,'#cbb8ad');
    }
    txt(s,296,327,'y',10,'#ceb3a4','middle');
    txt(s,311,379,'Z  /  AXIAL HEIGHT',9,'#baacb4','middle');
  }else{
    for(let y=0;y<=5;y++){const a=point(0,y),b=point(6,y);line(s,...a,...b,'#483748',.75,{'stroke-dasharray':'2 6'});txt(s,42,a[1]+3,String(y),10,muted,'end');}
    for(let z=0;z<=6;z++){const q=point(z,0);line(s,q[0],37,q[0],317,'#382c3b',.75);txt(s,q[0],340,String(z),10,muted,'middle');}
    txt(s,53,20,'TRANSVERSE y',10);txt(s,300,364,'AXIAL HEIGHT z',10,muted,'middle');
  }
  const group=node(s,'g',{id:'raygroup'}),g=data.tracks[selected];
  for(const flag of ['0','1']){
    tracks[selected].forEach((values,i)=>{
      if(g.receiver[i]!==flag)return;
      const pts=values.map((y,k)=>point(6*k/(values.length-1),y));
      path(group,coords(pts),flag==='1'?amber:violet,flag==='1'?1.12:.78,{'stroke-opacity':flag==='1'?.50:.29});
    });
  }
  node(s,'g',{id:'markers'});markHeight();$('raycount').textContent=g.receiver.split('1').length-1+' / '+g.n+' reach receiver';
}
function markHeight(){
  const z=Number($('height').value),slice=$('markers');if(!slice)return;
  $('zout').textContent=z.toFixed(2);slice.replaceChildren();
  const a=point(z,polar?-.65:-.10),b=point(z,polar?4.70:5.05);
  line(slice,...a,...b,'#ffdb92',1,{'stroke-opacity':.65,'stroke-dasharray':'3 3'});
  for(let i=0;i<tracks[selected].length;i+=3){
    const p=marker(i,z);
    node(slice,'circle',{cx:p[0],cy:p[1],r:1.45,fill:data.tracks[selected].receiver[i]==='1'?'#ffe0a2':'#cbafea',opacity:.8});
  }
  if(pencil)pencil.redraw();
}
function marker(i,z){
  const ys=tracks[selected][i],t=z/6*(ys.length-1),k=Math.floor(t),u=t-k;
  return point(z,ys[k]*(1-u)+ys[Math.min(ys.length-1,k+1)]*u);
}
// p5 draws the moving cross-section over the exportable vector geometry.
function startP5(){
  if(!window.p5||pencil)return;
  new p5(p=>{
    p.setup=()=>{const c=p.createCanvas(620,385);c.parent('sketch');p.pixelDensity(1);p.noLoop();pencil=p;p.redraw();};
    p.draw=()=>{p.clear();let z=Number($('height').value);p.noStroke();
      for(let i=0;i<tracks[selected].length;i+=2){
        const q=marker(i,z),hit=data.tracks[selected].receiver[i]==='1';
        p.fill(...(hit?[255,189,100,40]:[186,152,247,22]));p.circle(q[0],q[1],5);
        p.fill(...(hit?[255,222,153,180]:[216,183,252,110]));p.circle(q[0],q[1],1.5);
      }};
  });
}
function stop(){playing=false;cancelAnimationFrame(frame);$('play').textContent='▷ Trace lines';$('play').setAttribute('aria-pressed','false');}
function animate(now){
  if(!playing)return;
  const dt=clock?Math.min(now-clock,160):0;clock=now;
  let z=(Number($('height').value)+dt*.00048)%6;
  $('height').value=z.toFixed(2);markHeight();frame=requestAnimationFrame(animate);
}
$('play').onclick=()=>{if(playing)return stop();playing=true;clock=0;$('play').textContent='Ⅱ Pause trace';$('play').setAttribute('aria-pressed','true');frame=requestAnimationFrame(animate);};
$('height').oninput=()=>{stop();markHeight();};$('how').onclick=()=>{const e=$('guide');e.hidden=!e.hidden;$('how').setAttribute('aria-expanded',String(!e.hidden));};
function project(isPolar){polar=isPolar;$('dial').setAttribute('aria-pressed',String(polar));$('flat').setAttribute('aria-pressed',String(!polar));drawField();drawNumbers();}
$('dial').onclick=()=>project(true);$('flat').onclick=()=>project(false);
const percentage=v=>(v*100).toFixed(3)+'%';
function signedPercent(v){return (v<0?'−':v>0?'+':'')+(Math.abs(v)*100).toFixed(3)+'%';}
function drawNumbers(){
  $('printkey').textContent='Round '+data.rounds.at(-1).id+' · '+data.tracks[selected].shape.join(' × ')+' mesh. '+(polar?'Angle gives height z and radius gives transverse y. The painted disk is an illustration.':'Horizontal position gives height z. Vertical position gives transverse y.')+'  github.com/H-H-E/ra';
  const g=data.calibration,s=$('coverage');s.replaceChildren();
  const xpos=n=>126+n*15.9;
  [0,5,10,15,20].forEach(n=>{let x=xpos(n);line(s,x,14,x,134,n===20?'#e8ac6e':'#433745',.9,{'stroke-dasharray':n===20?'4 3':'2 6'});txt(s,x,153,n+'%',10,n===20?amber:muted,'middle');});
  grids.forEach((key,i)=>{
    let y=27+i*32,percentageValue=100*g[key].focused_packet.strict_overlap,mesh=data.tracks[key].shape.join('×');
    const color=key===selected?amber:'#b4a0cf';
    txt(s,2,y+4,mesh,12,color);line(s,126,y,xpos(percentageValue),y,color,3);
    node(s,'circle',{cx:xpos(percentageValue),cy:y,r:key===selected?4.2:3.1,fill:color,stroke:'#211722','stroke-width':1});
    txt(s,xpos(percentageValue)+10,y+4,percentageValue.toFixed(3)+'%',11,color);
  });
  drawFootprint();
  $('focusval').textContent=percentage(g[selected].focused_packet.strict_overlap);
  $('focusnote').textContent='None of '+data.candidates.toLocaleString('en-US')+' candidate pulses met the 20% requirement on both deciding meshes. All four rows show the same physical pulse.';
  const t=$('shift');t.replaceChildren();
  const sx=n=>44+(n+.30)/1.38*365,sy=78;
  line(t,sx(-.3),sy,sx(1.08),sy,'#70606a',1);
  for(const v of [-.25,0,.25,.50,.75,1]){const x=sx(v);line(t,x,sy-4,x,sy+5,'#9c8d98');txt(t,x,101,(v>0?'+':'')+v+'%',9,muted,'middle');}
  line(t,sx(1),18,sx(1),sy-6,'#e9ab74',1,{'stroke-dasharray':'4 4'});txt(t,sx(1),12,'+1% target',10,amber,'middle');
  const vals=data.broad.values,lanes=[];
  vals.forEach((v,i)=>{
    const x=sx(v*100);let lane=0;while(lanes[lane]?.some(old=>Math.abs(old-x)<10))lane++;
    (lanes[lane]??=[]).push(x);node(t,'circle',{cx:x,cy:65-lane*10,r:3.2,fill:violet});
  });
  const ci=data.broad.ci,lo=sx(ci.low*100),hi=sx(ci.high*100),x=sx(ci.mean*100);
  line(t,lo,118,hi,118,amber,2);line(t,lo,114,lo,122,amber);line(t,hi,114,hi,122,amber);
  path(t,'M'+x+' 112l6 6-6 6-6-6z',amber,1,{fill:amber});txt(t,(lo+hi)/2,140,'95% interval',10,amber,'middle');
  $('broadval').textContent=percentage(ci.mean).replace('-','−');$('shiftnote').textContent='Each violet point is one held-out geometry. The 95% interval runs from '+signedPercent(ci.low)+' to '+signedPercent(ci.high)+' of injected energy.';
  $('table').replaceChildren();
  const tbl=document.createElement('table');let html='<thead><tr><th>Mesh</th><th>Reaches receiver</th><th>Focused energy on target</th></tr></thead><tbody>';
  grids.forEach(k=>{const d=data.tracks[k];html+='<tr><td>'+d.shape.join(' × ')+'</td><td>'+(d.receiver.split('1').length-1)+' / '+d.n+'</td><td>'+percentage(g[k].focused_packet.strict_overlap)+'</td></tr>';});tbl.innerHTML=html+'</tbody>';$('table').append(tbl);
}
function drawFootprint(){
  const s=$('footmap');s.replaceChildren();const g=data.tracks[selected],cells=data.cells[selected];
  const dx=4/g.shape[0],dy=6/g.shape[1],scale=166,ox=151,oy=433;
  const xx=x=>ox+x*scale,yy=y=>oy-y*scale;
  const max=Math.max(...cells.map(c=>c[3]));
  for(const x of [-.1,.1,.3,.5,.7]){line(s,xx(x),16,xx(x),217,'#40313f',.7);txt(s,xx(x),236,x.toFixed(1),11,muted,'middle');}
  for(const y of [1.4,1.6,1.8,2,2.2,2.4]){line(s,xx(-.15),yy(y),xx(.78),yy(y),'#40313f',.7);txt(s,xx(-.15)-8,yy(y)+3,y.toFixed(1),10,muted,'end');}
  txt(s,xx(.77)+12,236,'x',11,muted);txt(s,xx(-.15)-27,16,'y',11,muted);
  for(const [x,y,strict,w] of cells){
    if(w>0)node(s,'rect',{x:xx(x-dx/2),y:yy(y+dy/2),width:dx*scale,height:dy*scale,
      fill:'#ffad65','fill-opacity':Math.sqrt(w/max)*.91,stroke:'#251d28','stroke-width':.55});
    if(strict>0){
      const q=dx*scale,hh=dy*scale;
      node(s,'rect',{x:xx(x-dx/2)+1,y:yy(y+dy/2)+1,width:q-2,height:hh-2,
        fill:'none',stroke:'#d4baff','stroke-width':1.6,'stroke-dasharray':'3 2'});
    }
  }
  const has=cells.some(c=>c[2]>0);
  $('footnote').textContent=has?'Amber gives relative injected energy within each cell. A violet outline marks any cell containing strictly newly connected flux. Change the mesh above to see how the target changes.':'The finest grid has no tagged cell at the central source plane. The small measured overlap comes from layers above or below this slice. Change the mesh above to see the coarser footprints.';
}
$('mesh').onchange=()=>{selected=$('mesh').value;drawField();drawNumbers();};
data.rounds.slice().reverse().forEach((r,i)=>{
  const d=document.createElement('details');d.className='round';d.open=i===0;
  const sum=document.createElement('summary'),inner=document.createElement('strong'),num=document.createElement('span');
  num.textContent='R'+r.id;inner.append(num,document.createTextNode(r.name));sum.append(inner);
  const p=document.createElement('p');p.textContent=r.description;
  const a=document.createElement('a');a.href='https://github.com/H-H-E/ra/blob/main/'+r.source;a.textContent='Data and methods ↗';d.append(sum,p,a);$('rounds').append(d);
});
$('save').onclick=()=>{
  const s=document.createElementNS(NS,'svg');s.setAttribute('xmlns',NS);s.setAttribute('viewBox','0 0 1020 600');s.setAttribute('width','1530');s.setAttribute('height','900');
  node(s,'rect',{width:1020,height:600,fill:bg});
  txt(s,38,42,'RA  /  FIELD ATLAS',16,amber);node(s,'text',{x:38,y:97,fill:'#fff2df','font-family':'Georgia,serif','font-size':40},'The magnetic imprint');
  const f=$('field').cloneNode(true);f.setAttribute('x','12');f.setAttribute('y','113');f.setAttribute('width','591');f.setAttribute('height','367');s.append(f);
  txt(s,635,160,'FOCUSED PULSE COVERAGE',13,amber);txt(s,635,186,'Same pulse across four meshes',13);
  const c=$('coverage').cloneNode(true);c.setAttribute('x','617');c.setAttribute('y','208');c.setAttribute('width','373');c.setAttribute('height','144');s.append(c);
  txt(s,635,384,'TWIST-ORDER SHIFT',13,amber);txt(s,635,412,'Held-out mean  '+signedPercent(data.broad.ci.mean),17,'#fff2df');
  txt(s,635,438,'95% interval  '+signedPercent(data.broad.ci.low)+' to '+signedPercent(data.broad.ci.high),12);
  txt(s,38,500,data.tracks[selected].shape.join(' × ')+' mesh · Gold reaches the receiver. Violet misses it.',13,'#ecd9d4');
  txt(s,38,527,polar?'Angle = axial height. Radius = transverse y. Central disk is artwork.':'Horizontal = axial height. Vertical = transverse y. Each line comes from an MHD checkpoint.',12);
  txt(s,38,565,'H-H-E/ra  ·  Dimensionless MHD simulation  ·  Round '+data.rounds.at(-1).id,12,muted);
  const url=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(s)],{type:'image/svg+xml'})),a=document.createElement('a');
  a.href=url;a.download='ra-field-plate-'+selected+'-'+(polar?'dial':'unrolled')+'.svg';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
};
window.addEventListener('beforeprint',stop);document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();});
drawField();drawNumbers();
// An open online atlas can pick up a subsequently published round. The archived
// HTML file remains self-contained, and file:// never initiates the update poll.
if(location.protocol==='https:'&&location.hostname==='raw.githack.com'){
  const poll=async()=>{
    if(document.hidden)return;
    try{
      const url='https://api.github.com/repos/H-H-E/ra/commits?path=index.html&per_page=1';
      const response=await fetch(url,{cache:'no-store'});
      if(!response.ok)return;
      const [revision]=await response.json();
      if(!/^[0-9a-f]{40}$/.test(revision?.sha||''))return;
      const remote=await fetch('https://raw.githubusercontent.com/H-H-E/ra/'+revision.sha+'/atlas/rounds.json');
      if(!remote.ok)return;
      const latest=await remote.json();
      if(latest.length>data.rounds.length){
        const a=$('refresh');a.textContent='New round '+latest.at(-1).id+' · Open latest ↗';
        a.href='https://raw.githack.com/H-H-E/ra/'+revision.sha+'/index.html';
        if(!$('liveUpdate')){const banner=a.cloneNode(true);banner.id='liveUpdate';banner.className='btn primary';banner.setAttribute('role','status');document.querySelector('.actions').append(banner);}
      }
    }catch{/* An offline atlas remains fully usable. */}
  };
  setInterval(poll,120000);poll();
}
