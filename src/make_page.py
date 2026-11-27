"""Build docs/index.html: an interactive mirror chart. Pick a trait, hover a line to see
the pair. Data are embedded so the page works offline and on GitHub Pages."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

TRAITS = {
    "egg": ("Egg size (measured)", "egg dry weight, diameter or volume, same measure on both twins"),
    "lmax": ("Body length", "FishBase maximum length (cm, total length)"),
    "body_depth": ("Body depth", "body depth / standard length, from the FishBase photo"),
    "head_len": ("Head length", "head length / standard length, from the FishBase photo"),
    "eye_diam": ("Eye size", "eye diameter / standard length, from the FishBase photo"),
    "caudal_ar": ("Tail-fin shape", "caudal fin aspect ratio, from the FishBase photo"),
}


def main():
    pt = pd.read_csv(ROOT / "data/derived/pair_traits.csv")
    pt = pt[(pt["group"] == "Fishes") & ~pt["east_atlantic_only"]]
    data = {}
    eg = pd.read_csv(ROOT / "data/derived/round2_eggs.csv").dropna(subset=["egg_lr"])
    allp = pd.read_csv(ROOT / "data/derived/pairs_sided.csv").set_index("pair_id")
    data["egg"] = [dict(id=r.pair_id, p=allp.loc[r.pair_id, "pacific_taxa"].replace(";", ", "),
                        a=allp.loc[r.pair_id, "atlantic_taxa"].replace(";", ", "), vp=round(r.egg_P, 4),
                        va=round(r.egg_A, 4), lr=round(r.egg_lr, 4),
                        div=None if np.isnan(allp.loc[r.pair_id, "mean_div"]) else float(allp.loc[r.pair_id, "mean_div"]))
                   for r in eg.itertuples()]
    for t in [k for k in TRAITS if k != "egg"]:
        rows = []
        for _, r in pt.dropna(subset=[f"{t}_lr"]).iterrows():
            if r[f"{t}_lr"] == 0:
                continue
            rows.append(dict(id=r["pair_id"], p=r["pacific"].replace(";", ", "), a=r["atlantic"].replace(";", ", "),
                             vp=round(float(r[f"{t}_P"]), 3), va=round(float(r[f"{t}_A"]), 3),
                             lr=round(float(r[f"{t}_lr"]), 4),
                             div=None if np.isnan(r["mean_div"]) else float(r["mean_div"])))
        data[t] = rows
    eg = pd.read_csv(ROOT / "data/lit_egg_size.csv")
    eggs = dict(car=int(eg["caribbean_larger"].sum()), pac=int(eg["pacific_larger"].sum()))
    meta = {k: dict(name=v[0], unit=v[1]) for k, v in TRAITS.items()}
    html = TEMPLATE.replace("__DATA__", json.dumps(data)).replace("__META__", json.dumps(meta)) \
        .replace("__EGGS__", json.dumps(eggs))
    (ROOT / "docs").mkdir(exist_ok=True)
    (ROOT / "docs/index.html").write_text(html, encoding="utf-8")
    print("wrote docs/index.html")


TEMPLATE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Mirror Seas</title>
<style>
:root{--bg:#1a1a19;--ink:#f0efec;--muted:#c3c2b7;--grid:#383835;--pac:#3987e5;--car:#d95926;--panel:#222220}
:root[data-theme="light"]{--bg:#fcfcfb;--ink:#0b0b0b;--muted:#52514e;--grid:#e4e3df;--pac:#2a78d6;--car:#eb6834;--panel:#f3f2ef}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,Segoe UI,sans-serif}
main{max-width:1000px;margin:0 auto;padding:28px 16px 60px}
h1{font-size:30px;margin:0 0 6px}p.lede{color:var(--muted);margin:0 0 20px;max-width:720px}
.controls{display:flex;flex-wrap:wrap;gap:8px;margin:12px 0 4px}
.controls button{background:var(--panel);color:var(--ink);border:1px solid var(--grid);border-radius:999px;padding:6px 14px;cursor:pointer;font:inherit;font-size:14px}
.controls button[aria-pressed="true"]{border-color:var(--ink);font-weight:600}
.wrap{display:grid;grid-template-columns:minmax(0,2fr) minmax(0,1fr);gap:20px;align-items:start}
@media(max-width:760px){.wrap{grid-template-columns:1fr}}
svg{width:100%;height:auto;display:block}
.card{background:var(--panel);border-radius:10px;padding:14px 16px}
.big{font-size:34px;font-weight:700;line-height:1.1}.muted{color:var(--muted);font-size:13px}
#tip{position:fixed;pointer-events:none;background:var(--panel);border:1px solid var(--grid);border-radius:8px;padding:8px 10px;font-size:13px;max-width:300px;display:none;z-index:9}
.legend span{display:inline-flex;align-items:center;gap:6px;margin-right:14px;font-size:13px;color:var(--muted)}
.legend i{width:18px;height:3px;border-radius:2px;display:inline-block}
a{color:var(--pac)}
</style></head><body><main>
<h1>Mirror Seas</h1>
<p class="lede">When the Isthmus of Panama closed, it split dozens of lineages into a Caribbean twin and an eastern Pacific twin.
The Pacific is rich in plankton, the Caribbean poor. Published studies find Caribbean twins lay bigger eggs in
<b id="eggline"></b>. Do their bodies diverge just as consistently? Pick a trait.</p>
<div class="controls" id="ctl" role="group" aria-label="trait"></div>
<div class="legend"><span><i style="background:var(--pac)"></i>Pacific twin larger</span><span><i style="background:var(--car)"></i>Caribbean twin larger</span></div>
<div class="wrap">
<div><svg id="chart" viewBox="0 0 600 520" role="img" aria-label="mirror chart"></svg></div>
<div class="card"><div class="muted" id="unit"></div><div class="big" id="tally"></div>
<div class="muted" id="tallysub"></div><hr style="border:0;border-top:1px solid var(--grid);margin:12px 0">
<div class="muted">For comparison, egg size:</div><div class="big" style="color:var(--car)" id="eggbig"></div>
<div class="muted">published pair comparisons in which the Caribbean twin has the bigger eggs</div></div>
</div>
<p class="muted" style="margin-top:22px">Pairs: DNA-confirmed sisters from O'Dea et al. 2016 (table S4) and Thacker 2017. Traits: FishBase v25.04.
Each line is centred on its own pair midpoint (log scale), so its tilt is the size ratio. Hover or tap a line for the species.
<a href="../README.md">Methods and caveats</a>.</p>
<div id="tip"></div>
</main>
<script>
const DATA=__DATA__, META=__META__, EGGS=__EGGS__;
try{const m=new URLSearchParams(location.search).get('theme');if(m)document.documentElement.dataset.theme=m}catch(e){}
document.getElementById('eggline').textContent=EGGS.car+' of '+(EGGS.car+EGGS.pac)+' comparisons';
document.getElementById('eggbig').textContent=EGGS.car+' / '+(EGGS.car+EGGS.pac);
const ctl=document.getElementById('ctl'),svg=document.getElementById('chart'),tip=document.getElementById('tip');
let cur='egg';
Object.keys(META).forEach(k=>{const b=document.createElement('button');b.textContent=META[k].name;b.onclick=()=>{cur=k;draw()};b.dataset.k=k;ctl.appendChild(b)});
const NS='http://www.w3.org/2000/svg';
function el(t,a){const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);return e}
function fmt(v){return v>=10?v.toFixed(0):v.toFixed(3)}
function draw(){
  [...ctl.children].forEach(b=>b.setAttribute('aria-pressed',b.dataset.k===cur));
  svg.innerHTML='';const rows=DATA[cur];const W=600,H=520,x0=150,x1=450,mid=H/2-10;
  const m=Math.max(...rows.map(r=>Math.abs(r.lr)))/2;const sc=(H/2-50)/m;
  svg.appendChild(el('line',{x1:60,x2:540,y1:mid,y2:mid,stroke:'var(--grid)'}));
  [['Pacific',x0],['Caribbean',x1]].forEach(([t,x])=>{const e=el('text',{x:x,y:H-12,'text-anchor':'middle',fill:'var(--muted)','font-size':15});e.textContent=t;svg.appendChild(e)});
  const sorted=[...rows].sort((a,b)=>Math.abs(a.lr)-Math.abs(b.lr));
  sorted.forEach(r=>{
    const c=r.lr>0?'var(--pac)':'var(--car)';const yp=mid-r.lr/2*sc,ya=mid+r.lr/2*sc;
    const g=el('g',{});const ln=el('line',{x1:x0,x2:x1,y1:yp,y2:ya,stroke:c,'stroke-width':2,'stroke-linecap':'round',opacity:.8});
    const hit=el('line',{x1:x0,x2:x1,y1:yp,y2:ya,stroke:'transparent','stroke-width':10});
    g.append(ln,el('circle',{cx:x0,cy:yp,r:4,fill:c,stroke:'var(--bg)','stroke-width':2}),el('circle',{cx:x1,cy:ya,r:4,fill:c,stroke:'var(--bg)','stroke-width':2}),hit);
    const show=ev=>{ln.setAttribute('stroke-width',4);ln.setAttribute('opacity',1);const pt=ev.touches?ev.touches[0]:ev;
      tip.style.display='block';tip.style.left=Math.min(pt.clientX+14,innerWidth-310)+'px';tip.style.top=(pt.clientY+14)+'px';
      tip.innerHTML='<b>'+r.id+'</b><br><span style="color:var(--pac)">Pacific</span>: <i>'+r.p+'</i> '+fmt(r.vp)+'<br><span style="color:var(--car)">Caribbean</span>: <i>'+r.a+'</i> '+fmt(r.va)+'<br>ratio '+Math.exp(r.lr).toFixed(2)+(r.div!=null?'<br>mtDNA divergence '+r.div+'%':'')};
    const hide=()=>{ln.setAttribute('stroke-width',2);ln.setAttribute('opacity',.8);tip.style.display='none'};
    g.addEventListener('mousemove',show);g.addEventListener('mouseleave',hide);g.addEventListener('touchstart',show,{passive:true});
    svg.appendChild(g)});
  const n=rows.length,k=rows.filter(r=>r.lr>0).length;
  document.getElementById('unit').textContent=META[cur].unit;
  document.getElementById('tally').textContent=(n-k)+' / '+n;
  document.getElementById('tallysub').textContent=(cur==='egg'?'pairs':'fish pairs')+' in which the Caribbean twin is larger';
}
draw();
</script></body></html>
"""

if __name__ == "__main__":
    main()
