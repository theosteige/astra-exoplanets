"""Produce the offline interactive plot directly from the control tables."""
from pathlib import Path
import csv,json,argparse
HERE=Path(__file__).resolve().parent
def content():
    rows={}
    for kind in ('detector','time'):
        with (HERE/'checks/phase'/('qlp_'+kind+'.csv')).open()as fp:
            for row in csv.DictReader(fp):
                block=rows.setdefault(row['field'],{'detector':[],'time':[]})
                if kind=='time' and row['comparable']!='True':continue
                who=('TIC '+row['tic']) if kind=='detector' else ('%+.1f h shift'%float(row['hours']))
                record=[who,*[round(float(row[k]),3)for k in ('first','second','mean')]]
                if who=='TIC 425561347':block['target']=record
                else:block[kind].append(record)
    for item in rows.values():
        assert len(item['detector'])==64 and len(item['time'])==364
    return TEMPLATE.replace('__SERIES__',json.dumps(rows,separators=(',',':')).replace('<','\\u003c'))

TEMPLATE="""<!DOCTYPE html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Two earlier visits · TOI-2215</title>
<style>
*{box-sizing:border-box}body{margin:0;font:13px/1.5 system-ui,-apple-system,sans-serif;color:var(--foreground,#183145);font-variant-numeric:tabular-nums}
main{--ink:var(--foreground,#183145);--mut:color-mix(in srgb,var(--ink) 73%,transparent);--faint:color-mix(in srgb,var(--ink) 14%,transparent);--sea:var(--chart-1,#006e70);--blue:var(--chart-2,#426d9a);--rust:var(--chart-5,#a04420);color:var(--ink);max-width:855px;margin:auto;padding:16px 18px}
@media(prefers-color-scheme:dark){main{--ink:var(--foreground,#edf3fa);--sea:var(--chart-1,#48c6be);--blue:var(--chart-2,#9dbfe6);--rust:var(--chart-5,#ffab7c)}}
header,nav,.choose,.val,.legend{display:flex;align-items:center;gap:9px;flex-wrap:wrap}
header,nav,.val{justify-content:space-between}
h1{font-size:21px;line-height:1.2;letter-spacing:-.03em;font-weight:620;margin:0}
p{margin:5px 0;color:var(--mut)}
header span{color:var(--sea);font-size:12px;font-weight:600}
button,select{font:inherit;border:1px solid var(--faint);border-radius:6px;background:transparent;color:var(--ink);padding:5px 10px;cursor:pointer}
button:hover,select:hover{border-color:var(--sea)}
select{max-width:100%;padding:5px 4px}select option{background:Canvas;color:CanvasText}
button[aria-pressed=true]{background:var(--sea);color:white;border-color:var(--sea)}
@media(prefers-color-scheme:dark){button[aria-pressed=true]{color:#12202b}}
nav{border-top:1px solid var(--faint);margin:13px 0 6px;padding-top:12px}
.choose{gap:5px}
.legend{font-size:12px;gap:17px;color:var(--mut)}
i{display:inline-block;width:9px;height:9px;background:var(--blue);margin:0 5px 0 1px;border-radius:50%}
i.target{background:var(--sea);border-radius:1px;transform:rotate(45deg)}
i.sel{background:var(--rust)}
svg{display:block;width:100%;touch-action:pan-y;overflow:visible}
svg text{font-family:inherit;fill:var(--mut);font-size:12px}
.val{margin-top:7px;border-top:1px solid var(--faint);border-bottom:1px solid var(--faint);padding:10px 0;font-size:12.5px}
.val strong{font-weight:620;color:var(--ink)}
#readout{color:var(--rust);font-weight:600}
#caption{font-size:13px;margin-top:10px}
footer{color:var(--mut);font-size:11.7px;margin-top:6px}
@media(max-width:520px){main{padding:11px 9px}h1{font-size:18px}button,select{font-size:12px}.legend{font-size:11.5px;gap:9px}.val{font-size:12px;gap:5px}nav{margin-top:10px}}
</style></head>
<body><main>
<header><h1>Did other stars dim at the same times?</h1><span>TOI-2215 · TESS Sector 13</span></header>
<p>Each point shows the fitted loss at two predicted crossings, 14.245 days apart. Positive values mean dimming.</p>
<nav aria-label="Comparison settings"><div class="choose"><button id="detector" aria-pressed="true">Nearby stars</button><button id="time" aria-pressed="false">Shifted times</button></div>
<label>Flux <select id="field">
<option value="KSPSAP_FLUX">Standard corrected</option>
<option value="SAP_FLUX">Simple aperture</option>
<option value="KSPSAP_FLUX_SML">Small corrected</option>
<option value="KSPSAP_FLUX_LAG">Large corrected</option>
</select></label></nav>
<div class="legend"><span><i class="target"></i>Target</span><span><i></i><span id="leg">Comparison star</span></span><span><i class="sel"></i>Selected control</span></div>
<svg id="chart" role="img" aria-label="Paired transit depths. The target lies toward the upper right. Choose a comparison to see its values."></svg>
<div class="val"><label>Inspect <select id="pick" aria-label="Inspect a control by mean depth"></select></label><span id="readout"></span><strong id="target"></strong></div>
<p id="caption" aria-live="polite"></p>
<footer id="limits"></footer>
</main><script>
"use strict"
const data=__SERIES__
const el=id=>document.getElementById(id)
const n=v=>Math.round(v).toLocaleString('en-US').replace('-','−')
let mode="detector", selected=0,rows=[],locations=[],W,H
const cur=()=>data[el("field").value]
function reset(){
 rows=cur()[mode].slice().sort((a,b)=>b[3]-a[3])
 selected=0
 el("pick").replaceChildren(...rows.map((d,i)=>new Option((i+1)+". "+d[0],i)))
 el("leg").textContent=mode==="detector"?"Comparison star":"Shifted pair"
 for (const v of ["detector","time"]) el(v).setAttribute("aria-pressed",String(mode===v))
 draw()
}
function draw(){
 const chart=el("chart"),target=cur().target
 W=Math.max(308,chart.clientWidth);H=Math.round(Math.max(300,Math.min(367,W*.49)))
 chart.setAttribute("viewBox","0 0 "+W+" "+H)
 const left=64,right=W-15,upper=22,bottom=H-44
 const pos=v=>left+(right-left)*(v+2000)/4000,up=v=>bottom-(bottom-upper)*(v+2000)/4000
 const line=(x,y,u,v,color="var(--faint)",w=1)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+color+'" stroke-width="'+w+'"/>'
 const txt=(x,y,s,anchor='middle',attr='')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" '+attr+'>'+s+'</text>'
 let html=''
 for(const k of [-2000,-1000,0,1000,2000]){
  const col=k===0?"var(--mut)":"var(--faint)"
  html+=line(pos(k),upper,pos(k),bottom,col,k===0?.85:.8)+line(left,up(k),right,up(k),col,k===0?.85:.8)
  html+=txt(pos(k),bottom+17,n(k),k===2000?'end':'middle')+txt(left-8,up(k)+4,n(k),'end')
 }
 html+=txt((left+right)*.5,H-3,'First visit loss (ppm)')+txt(0,0,'Second visit loss (ppm)','middle','transform="translate(11 '+((upper+bottom)*.5)+') rotate(-90)"')
 html+='<path d="M'+pos(2*target[3]-2000)+' '+upper+' L'+right+' '+up(2*target[3]-2000)+'" stroke="var(--sea)" stroke-dasharray="4 4" fill="none"/>'
 locations=rows.map(r=>[pos(r[1]),up(r[2])])
 locations.forEach(([x,y],i)=>{html+='<circle cx="'+x+'" cy="'+y+'" r="'+(mode==="time"?2.4:3.8)+'" fill="var(--blue)" opacity="'+(mode==="time"?.48:.72)+'"/>'})
 const [x,y]=locations[selected]
 html+='<circle cx="'+x+'" cy="'+y+'" r="7.5" stroke="var(--rust)" stroke-width="1.3" fill="none"/><circle cx="'+x+'" cy="'+y+'" r="4.6" fill="var(--rust)"/>'
 const a=pos(target[1]),b=up(target[2])
 html+='<path d="M'+a+' '+(b-7)+'l7 7 -7 7 -7 -7Z" fill="var(--sea)"/>'
 html+=txt(a+10,b-18,'Target','start','style="font-weight:620;fill:var(--sea)"')+line(a+9,b-15,a+3,b-8,'var(--sea)')
 chart.innerHTML=html
 const k=rows.filter(q=>q[3]>=target[3]).length
 const rev=rows.filter(q=>-q[3]>=target[3]).length
 el('readout').textContent='Selected visits  '+n(rows[selected][1])+' / '+n(rows[selected][2])+' ppm'
 el('target').textContent='Target  '+n(target[1])+' / '+n(target[2])+' ppm'
 el("caption").textContent="The dashed line marks the target’s mean loss of "+n(target[3])+" ppm. "+(k===0?"None":k===1?"One":k)+" of "+rows.length+" controls reached it. "+(rev===0?"None":rev===1?"One":rev===2?"Two":rev)+" showed an equally large or larger brightening."
 el('limits').textContent=(mode==="detector"?"The 64 nearest eligible stars share the same camera and detector.":"The 364 off-time pairs on this star reuse exposures and are correlated.")+" Both previously reported signals are fitted as nuisance shapes. These counts do not measure the probability of a planet."
}
el("field").onchange=reset
el("pick").onchange=()=>{selected=Number(el("pick").value);draw()}
for (const v of ["detector","time"]) el(v).onclick=()=>{mode=v;reset()}
el('chart').addEventListener('pointerdown',e=>{
 const box=el("chart").getBoundingClientRect()
 const x=(e.clientX-box.left)*W/box.width,y=(e.clientY-box.top)*H/box.height
 let best=18
 locations.forEach(([u,v],i)=>{let d=Math.hypot(u-x,v-y);if(d<best){best=d;selected=i}})
 el('pick').value=selected;draw()
})
window.addEventListener('resize',draw)
reset()
</script></body></html>
"""
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=HERE/'reproduced')
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    (a.out/'archive-controls.html').write_text(content())
