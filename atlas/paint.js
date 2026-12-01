// Rebuild the central illustration with the browser bundle of H-H-E/PoiesisPainterPackage.
// The solar disk is artwork. The curves surrounding it come from MHD checkpoints.
async function paintSolarDisk(canvas) {
  const size = 384;
  let seed = 28119;
  function rand() { seed = (1664525 * seed + 1013904223) >>> 0; return seed / 4294967296; }
  const colors = ['#81293a','#bc382d','#e8642e','#f9a043','#ffd889','#542036'];
  const materials = Object.fromEntries(colors.map((color,i) => ['m'+i, {
    medium: i === 5 ? 'ink' : 'oil', color, size: i === 5 ? .006 : .012,
    opacity: .74, roughness: .57, bristles: 12, load: .84
  }]));
  const commands=[];
  for(let i=0;i<1450;i++) {
    let x=rand(), y=rand(), t=rand()*Math.PI*2;
    const theta=Math.sin(x*11+Math.cos(y*8))*.7 + .48*Math.cos(y*13-x*4);
    const length=.008+.09*rand()**2;
    const heat=Math.sin(17*x+5*Math.sin(5*y))*.16+Math.cos(16*y-3*x)*.14+.22*(1-y)+rand()*.65;
    const pigment=rand()<.09?5:Math.max(0,Math.min(4,Math.floor(heat*5)));
    const path=[];
    for(let j=0;j<5;j++) {
      const u=j/4, bend=theta+.42*Math.sin(t+u*3);
      path.push([x,y,.25+.59*Math.sin(.1+u*2.9)]);
      x+=Math.cos(bend)*length/4;y+=Math.sin(bend)*length/4;
    }
    commands.push({id:'f'+i,op:'stroke',material:'m'+pigment,path});
  }
  canvas.width=canvas.height=size;
  const painter=new PoiesisPaint.Painter(canvas);
  await painter.render({version:'1.0',width:size,height:size,seed:28119,background:'#cf592c',
    paper:{texture:.65,absorbency:.47},materials,layers:[{id:'filaments',commands}]});
  const ctx=canvas.getContext('2d');
  const img=ctx.getImageData(0,0,size,size);
  for(let y=0;y<size;y++) for(let x=0;x<size;x++) {
    const i=4*(x+y*size),u=(x+.5-size/2)/(size/2),v=(y+.5-size/2)/(size/2);
    const normal=Math.sqrt(Math.max(0,1-u*u-v*v));
    const rim=Math.exp(-Math.abs(1-Math.hypot(u,v))*42);
    const illumination=.66+.45*normal-.19*u-.16*v;
    img.data[i]=Math.min(255,img.data[i]*illumination+34*rim);
    img.data[i+1]=Math.min(255,img.data[i+1]*illumination+53*rim);
    img.data[i+2]=Math.min(255,img.data[i+2]*illumination+26*rim);
  }
  ctx.putImageData(img,0,0);
  return canvas.toDataURL('image/jpeg',.86);
}
