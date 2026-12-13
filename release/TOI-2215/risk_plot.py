"""Build the interactive probability comparison from the TRICERATOPS tables."""
from pathlib import Path
import argparse
import csv
import json
import math

HERE = Path(__file__).resolve().parent
LABELS = (
    "Adopted", "Quadratic trend", "Mask earlier signals", "Extra sky term",
    "50% more noise", "Gaia host", "Weaker imaging", "Brighter neighbors",
    "Catalog red flux", "Mismatched stars", "Smaller host", "Larger host",
    "Four-minute bins", "Joint A", "Joint B", "Joint C")
WIDE = {
    "none_1_main_clean_1_1250000_9": "No imaging",
    "none_1_main_clean_1_500000_7": "No imaging, pilot",
    "soar_1_fine_clean_1_1000000_9": "Finer bins",
    "soar_1_main_clean_1.5_1250000_9": "50% more noise",
    "soar_1_main_clean_1_1500000_9": "Standard",
    "soar_1_main_clean_1_500000_7": "Standard, pilot",
    "soar_1_main_gaiaBad_1_620000_7": "Mismatched stars",
    "soar_1_main_gaiaBright_1_620000_7": "Brighter neighbors",
    "soar_1_main_gaiaGlow_1_620000_7": "Bright, hotter star",
    "soar_1_main_gaiaNom_1_620000_7": "Nominal field",
    "soar_1_main_gaiaRP_1_620000_7": "Catalog red flux",
    "soar_1_quad_clean_1_1250000_9": "Quadratic trend",
    "soar_1_sap_clean_1_1250000_9": "Simple aperture"}
ORDER = ("Core · Adopted", "Outer · Adopted", "SPOC · Standard",
         "Core · Joint A", "Outer · Joint A", "Core · Joint B", "Outer · Joint B",
         "Core · Joint C", "Outer · Joint C", "SPOC · Quadratic trend",
         "SPOC · 50% more noise", "SPOC · No imaging")


def read(key):
    with (HERE / "validation" / (key + ".csv")).open() as src:
        return list(csv.DictReader(src))


def export():
    labels = {}
    for prefix in [253, 254, 255, 256, 257, 258]:
        first = 0 if prefix < 255 else 10 if prefix < 257 else 13
        for index in range(10 if first == 0 else 3):
            labels[prefix * 1000 + index * 100 + 99] = LABELS[first + index]
    raw = read("integrations")
    out = []
    for r in read("summary"):
        k = r["config"]
        if k.startswith("spoc_"):
            group = "SPOC"
            label = WIDE[k[5:]]
        else:
            group = "Core" if k.startswith("core") else "Outer"
            label = labels[int(k.split("_")[-1])]
        name = group + " · " + label
        trials = [x for x in raw if x["config"] == k]
        if len(trials) != int(r["planned"]):
            raise ValueError(k)
        record = dict(id=k, aperture=group, label=label, name=name, samples=int(r["N"]),
                      noise=round(float(r["sigma_ppm"]), 1),
                      index=ORDER.index(name) if name in ORDER else -1,
                      stored=[int(x["seed"]) for x in trials])
        for metric in ("FPP", "NFPP"):
            values = [float(x[metric]) for x in trials]
            mean = float(r[metric])
            if not math.isclose(mean, math.fsum(values) / len(values), rel_tol=2.e-8):
                raise ValueError("inconsistent " + k)
            record[metric] = [mean] + values
        out.append(record)
    return out


PAGE = r"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>TOI-2215 · Sensitivity of the transit interpretation</title>
<style>
*{box-sizing:border-box}
body{margin:0;font:13px/1.52 var(--font-sans,system-ui),sans-serif;font-variant-numeric:tabular-nums;color:var(--foreground,#173042)}
main{--ink:var(--foreground,#173042);--blue:var(--chart-2,#2271a1);--warm:var(--chart-5,#b5441e);--dim:color-mix(in srgb,var(--ink) 74%,transparent);--rule:color-mix(in srgb,var(--ink) 13%,transparent);max-width:870px;margin:0 auto}
@media(prefers-color-scheme:dark){body{color:var(--foreground,#eff5fa)}main{--ink:var(--foreground,#eff5fa);--blue:var(--chart-2,#7ad4ca);--warm:var(--chart-5,#ffac7e)}}
h1{font-size:20px;font-weight:630;letter-spacing:-.025em;line-height:1.22;margin:0 0 5px}
p{margin:4px 0;color:var(--dim)}
nav,.group,.legend,.info{display:flex;align-items:center;flex-wrap:wrap;gap:7px}
nav{justify-content:space-between;margin:14px 0 10px}
button,select{font:inherit;color:inherit;cursor:pointer}
button,select{background:transparent;border:1px solid var(--rule);border-radius:6px;padding:5px 10px;font-weight:550}
select{color-scheme:light dark}option{color:var(--ink);background:var(--background,Canvas)}
button[aria-pressed=true]{background:color-mix(in srgb,var(--blue) 11%,transparent);border-color:var(--blue)}
button:focus-visible,select:focus-visible{outline:2px solid var(--blue);outline-offset:1px}
.legend{font-size:12px;color:var(--dim);margin:0 0 4px;gap:14px}
.legend b{color:var(--blue)}.legend .fail,.warn{color:var(--warm)}
.row{display:grid;width:100%;grid-template-columns:clamp(128px,32%,190px) 1fr 96px;align-items:center;gap:0;border:none;border-bottom:1px solid var(--rule);border-radius:0;font-weight:450;text-align:left;padding:0}
button.row:hover,button.row[aria-current=true]{background:color-mix(in srgb,var(--blue) 7%,transparent)}
.tag{line-height:1.16;padding:5px 5px 5px 0}
.scale{font-size:11px;color:var(--dim);font-weight:500}
.graph{position:relative;height:33px}
.grid,.tick,.mark,.trail,.band{position:absolute;display:block}
.grid{height:100%;border-left:1px solid var(--rule)}
.cut{border-left:1.5px dashed var(--warm)}
.tick{top:9px;transform:translateX(-50%);white-space:nowrap}
.band{right:0;top:0;height:100%;background:color-mix(in srgb,var(--warm) 5%,transparent)}
.mark,.trail{background:var(--blue);color:var(--blue);top:50%}
.breach{background:var(--warm);color:var(--warm)}
.mark{width:9px;height:9px;border-radius:100%;transform:translate(-50%,-50%);outline:1px solid var(--background,Canvas)}
.mark.breach{border-radius:1px;transform:translate(-50%,-50%) rotate(45deg)}
.trail{height:2px;transform:translateY(-50%);min-width:1px}
.val{text-align:right;font-weight:570}
#chart{border-top:1px solid var(--rule)}
.info{font-size:12px;margin:10px 0 0;gap:2px 15px}
#detail{min-height:64px;line-height:1.45}
#context{font-size:12px;margin:8px 0 2px;border-top:1px solid var(--rule);padding-top:8px}
@media(max-width:530px){body{font-size:12px}.row{grid-template-columns:112px 1fr 82px}.graph{height:37px}.tick{font-size:10px}button,select{padding:5px 6px}.legend{font-size:11px;gap:10px}.tag{font-size:11.5px}.info{gap:0 9px}h1{font-size:18px}}
</style>
<main>
<h1>TOI-2215 · What changes the odds?</h1>
<p id="intro"></p>
<nav><div class="group" aria-label="Probability">
<button id="FPP">All false positives</button><button id="NFPP">Nearby stars</button></div>
<select aria-label="Aperture" id="group"><option value="overview">Key comparisons</option><option value="Core">Core aperture</option><option value="Outer">Outer aperture</option><option value="SPOC">SPOC wide aperture</option></select></nav>
<div class="legend"><span><b>●</b> Below limit</span><span><b class="fail">◆</b> Above limit</span><span>━ Run range</span><span id="limit"></span></div>
<div id="chart" aria-label="Mean and range of model probabilities"></div>
<div id="detail" aria-live="polite"></div>
<p id="context">Select a row to inspect the runs. Each point is the mean for one model. Ranges show variation across random seeds. All models use the same four discovery sectors. These probabilities leave out survey selection and instrumental false alarms.</p>
</main>
<script>
const cases=__CASES__;
const el=x=>document.getElementById(x),chart=el('chart');
const format=x=> (x*100).toPrecision(3).replace(/0+$/,'').replace(/\.$/,'')+'%';
let metric='NFPP', selected='Core · Adopted';
const n=cases.reduce((n,r)=>n+r.stored.length,0), misses=cases.filter(r=>r.FPP[0]>=.01||r.NFPP[0]>=.001).length;
el('intro').textContent=n+' runs across '+cases.length+' models. Both adopted extractions pass. '+misses+' model means miss at least one of the two limits.';
function more(r){
  selected=r.name;
  for(const b of chart.querySelectorAll('button'))b.setAttribute('aria-current',String(b.dataset.name==selected));
  const runs=r[metric].slice(1),total=r.stored.length;
  let text='The two custom extractions reduce light from the bright companion 62.61 arcseconds away.';
  if(r.label=='Joint A')text='Omits sector 94 and masks earlier signals, with brighter neighbors, weaker imaging constraints and 25% extra noise.';
  else if(r.label=='Joint B')text='Uses a quadratic trend and Gaia host properties, with brighter neighbors, weaker imaging constraints and 25% extra noise.';
  else if(r.label=='Joint C')text='Extreme case with 50% extra noise. The assumed southeast neighbor is 12.4 times brighter than the spectral grid allows at its measured Gaia brightness.';
  else if(r.label.startsWith('No imaging'))text='This comparison removes the measured SOAR constraint on unseen companions. It tests dependence on that observation.';
  else if(r.aperture=='SPOC')text='Wide pipeline aperture. A bright neighbor dominates the two high nearby probabilities. Resolved images strongly disfavor eclipses on that star.';
  else if(r.label!='Adopted')text='One configuration change applied to a custom extraction. These trials share measurements with the adopted cases.';
  el('detail').innerHTML='<div class="info"><strong>'+r.name+'</strong><span>'+total+' × '+(r.samples/1e6)+' M draws</span><span>'+r.noise+' ppm noise</span><span>'+metric+' range '+format(Math.min(...runs))+' – '+format(Math.max(...runs))+'</span></div><p>'+text+'</p>';
}
function plot(){
  chart.replaceChildren();
  for(const code of ['FPP','NFPP'])el(code).setAttribute('aria-pressed',String(code==metric));
  const mode=el('group').value,near=metric=='NFPP',limit=near ? .001 : .01;
  const min=near ? -5.65 : -1.74, max=near ? .15 : .47;
  const pos=x=>100*(Math.log10(x*100)-min)/(max-min);
  const ticks=near?[.0000001,.00001,.001]:[.0005,.002,.01];
  el('limit').textContent=metric+' limit '+format(limit)+' · log scale';
  function graph(head){
    return '<span class="graph">'+(head?'':'<i class="band" style="left:'+pos(limit)+'%"></i>')+ticks.map(x=>head?'<span class="tick '+(x==limit?'warn':'')+'" style="left:'+pos(x)+'%">'+format(x)+'</span>':'<i class="grid '+(x==limit?'cut':'')+'" style="left:'+pos(x)+'%"></i>').join('')+'</span>';
  }
  const rows=cases.filter(r=>mode=='overview'?r.index>=0:r.aperture==mode);
  if(mode=='overview')rows.sort((a,b)=>a.index-b.index);
  chart.innerHTML='<div class="row scale"><span>Model</span>'+graph(true)+'<span class="val">Mean '+metric+'</span></div>';
  for(const r of rows){
    const b=document.createElement('button'),v=r[metric],values=v.slice(1);
    const mid=pos(v[0]),low=pos(Math.min(...values)),high=pos(Math.max(...values)),bad=v[0]>=limit;
    b.className='row';b.dataset.name=r.name;b.type='button';
    b.innerHTML='<span class="tag">'+(mode=='overview'?r.name:r.label)+'</span>'+graph(false)+'<span class="val '+(bad?'warn':'')+'">'+format(v[0])+'</span>';
    b.querySelector('.graph').insertAdjacentHTML('beforeend','<i class="trail '+(bad?'breach':'')+'" style="left:'+low+'%;width:'+(high-low)+'%"></i><i class="mark '+(bad?'breach':'')+'" style="left:'+mid+'%"></i>');
    b.onclick=()=>more(r);chart.appendChild(b);
  }
  more(rows.find(r=>r.name==selected)||rows[0]);
}
el('group').onchange=plot;
for(const k of ['FPP','NFPP'])el(k).onclick=()=>{metric=k;plot()};
plot();
</script></html>"""


def render():
    return PAGE.replace("__CASES__", json.dumps(export(), separators=(",", ":"))) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "reproduced")
    out = parser.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    (out / "sensitivity.html").write_text(render())
