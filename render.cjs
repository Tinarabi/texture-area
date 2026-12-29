const fs = require('node:fs')
const data = JSON.parse(fs.readFileSync('results.json','utf8'))

function panel(w, color, index, angle, access) {
  const s = w.scans[index]
  const text = (x,y,t,size=15,fill='#142f37') =>
    `<text x="${x}" y="${y}" fill="${fill}" font-size="${size}">${t}</text>`
  const line = (points,c=color,style='') =>
    `<polyline points="${points.join(' ')}" fill="none" stroke="${c}" stroke-width="2" ${style}/>`
  const path = s.profile_nm
  const xy = (x,y,z) => {
    const a=angle*Math.PI/180
    return [(210+270*(x*Math.cos(a)-y*Math.sin(a))).toFixed(2),
      (176+124*(x*Math.sin(a)+y*Math.cos(a))-z*.066).toFixed(2)]
  }
  let svg = text(16,30,`λ = ${w.lambda_um} μm`,21,color)
    +text(270,30,`${s.ratio.toFixed(5)} ×`,23,color)
    +text(16,55,`Sample RMS ${s.rms_nm.toFixed(1)} nm · slope RMS ${s.slope_rms.toFixed(3)}`)
  for(let i=0;i<23;i++){
    const pts = path.map((z,j)=>xy(j/(path.length-1)-.5,i/22-.5,z))
    svg += line(pts,color,'style="stroke-width:1.45"')
  }
  svg += text(16,307,'Height (nm) across 16 μm')
  svg += text(12,334,'+400',13)+text(12,398,'−400',13)
  svg += line([[57,360],[395,360]],'#ccd6d5')
  svg += line(path.map((z,i)=>[57+338*i/(path.length-1),360-z*.08]))
  svg += text(16,432,'Area / footprint    ·    dashed = continuum')
  for(const r of [1,1.15,1.3]){
    const y=561-340*(r-1)
    svg += text(10,y+5,r.toFixed(2),14)+line([[57,y],[395,y]],'#dce3e1')
  }
  const points=w.scans.map((u,j)=>[59+55*j,561-340*(u.ratio-1)])
  const ref = 561-340*(w.exact-1)
  svg += line([[57,ref],[395,ref]],'#263e43','stroke-dasharray="5 6"')+line(points)
  points.forEach(([x,y],j)=>{
    svg += `<circle cx="${x}" cy="${y}" r="${j===index?6:3}" fill="${color}"/>`
    if(j%2===0) svg += text(x-16,586,w.scans[j].pitch_nm,14)
  })
  svg += text(152,612,'Pitch (nm)') + text(16,646,`Access proxy ${(1+access*(s.ratio-1)).toFixed(4)} ×`,17,color)
  return svg
}
const colors=['#08686c','#a23d15']
let still='<svg xmlns="http://www.w3.org/2000/svg" width="880" height="742" font-family="sans-serif"><rect width="100%" height="100%" fill="#faf9f3"/><text x="26" y="34" font-size="21">Simulated  ·  250 nm RMS on a 16 μm square</text><text x="26" y="61">31.25 nm pitch   /   vertical scale ×4.4   /   50% of excess area accessible by assumption</text>'
data.waves.forEach((w,i)=>still+=`<g transform="translate(${10+440*i} 74)">${panel(w,colors[i],6,30,.5)}</g>`)
fs.writeFileSync('comparison.svg',still+'</svg>\n')
fs.writeFileSync('index.html',`<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1"><title>Equal height, different area</title>
<style>
body{max-width:900px;margin:2em auto;padding:0 12px;color:#142f37;background:#faf9f3;font:17px/1.5 system-ui}
h1{font:2.2em Georgia;margin:.4em 0}main,form{display:flex;flex-wrap:wrap;justify-content:space-between}
form{padding:1em 0;border-block:1px solid #9db2b0;gap:12px}
input{display:block;width:100%;accent-color:#08686c}button{font:inherit;padding:.45em 1em;color:white;background:#143d43;border:none}
svg{flex:1 1 330px;min-width:0;width:100%}a{color:#08686c}
</style>
<h1>Equal height, different area</h1>
Simulated · 250 nm RMS on a 16 μm square · vertical scale ×4.4
<p>Try a 2,000 nm pitch. Sampling every cycle at the same phase can hide an entire wave.</p>
<form>
<label for="step">Pitch <output id="nm"></output><input id="step" type="range" min="0" max="6" value="6"></label>
<label for="angle">Rotation <output id="deg"></output><input id="angle" type="range" min="-180" max="180" value="30"></label>
<label for="share">Access <output id="pct"></output><input id="share" type="range" min="0" max="100" value="50"></label>
<button type="reset">Reset</button></form>
<noscript><img width="100%" src="comparison.svg" alt="The shorter wave has a larger geometric area at fine pitch"></noscript>
<main><svg viewBox="0 0 420 664" role="img" aria-label="Long wave"></svg><svg viewBox="0 0 420 664" role="img" aria-label="Short wave"></svg></main>
<p>Access is a hypothetical fraction of the area above the footprint. A scan alone cannot predict electrical properties.</p>
<a download href="comparison.svg">Download fixed figure</a> · <a download href="results.json">All simulated scans</a>
<script>
${panel}
const waves=${JSON.stringify(data.waves)}, colors=${JSON.stringify(colors)}
function draw(){
 const [j,a,f]=Array.from(document.querySelectorAll('input'),i=>+i.value)
 document.querySelector('#nm').value=waves[0].scans[j].pitch_nm+' nm'
 document.querySelector('#deg').value=a+'°'
 document.querySelector('#pct').value=f+'%'
 document.querySelectorAll('svg').forEach((el,i)=>el.innerHTML=panel(waves[i],colors[i],j,a,f/100))
}
document.oninput=draw
document.onreset=()=>setTimeout(draw)
draw()
</script></html>\n`)
