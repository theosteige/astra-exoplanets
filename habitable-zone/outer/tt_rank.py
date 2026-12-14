"""Metadata-only ranking of TTV sensitivity on TESS exposures opened for discovery."""
from pathlib import Path
from collections import defaultdict,Counter
import csv,math,os,json,gzip,io,hashlib
import numpy as np
H=Path(os.environ['HIST'])if 'HIST'in os.environ else None
V=Path('ttv')
def read(f):
    with open(f,newline='')as z:return list(csv.DictReader(z))
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def write(p,rows):
    z=io.StringIO(newline='');w=csv.DictWriter(z,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    b=z.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
def num(v):
    try:return float(v)
    except (TypeError,ValueError):return float('nan')
def catalogs(stars):
    allb=defaultdict(list)
    prior=H/'results/ps_compact.csv';toi=H/'ref/nasa_toi.dat'
    for path in [prior,toi]:
        for row in read(path):
            t=row.get('tic',row.get('tid'))
            if t not in stars:continue
            if path==prior:
                if row['tran_flag']!='1':continue
                label=row['pl_name'];disp='confirmed'
                p,e,d,h,r=[num(row[k])for k in ['pl_orbper','pl_tranmid','depth','pl_trandur','pl_rade']]
            else:
                label=row['toidisplay'];disp=row['tfopwg_disp']
                if disp not in ['PC','CP','KP','APC']:continue
                p,e,d,h,r=[num(row[k])for k in ['pl_orbper','pl_tranmid','pl_trandep','pl_trandurh','pl_rade']]
            if not (0.22<p<160 and math.isfinite(e)and 2450000<e<2462000):continue
            if any(abs(q['period']/p-1)<.003 for q in allb[t]):continue
            if not .28<h<11.:h=.80*float(stars[t]['tau'])*24*p**(1./3.)
            if not 15<=d<250000:
                if .10<r<20:d=(r/109.076/float(stars[t]['rad']))**2*1e6
                else:continue
            if not .1<r<50:r=109.076*float(stars[t]['rad'])*math.sqrt(d/1.e6)
            allb[t].append(dict(tic=t,name=label,disp=disp,period=p,epoch_bjd=e,depth_ppm=d,hours=h,radius=r))
    return allb
def inventory(stars):
    by=defaultdict(list);res=Counter();fallback=Counter()
    for r in read('split.csv'):
        t=r['tic']
        if t not in stars:continue
        sec=int(r['sector'])
        if r['role']!='discovery' or r['discovery']!='True':
            res[t]+=int(r['role']=='test');continue
        if r['method']!='2min':continue
        candidates=[Path(d)/t/f'{sec:03d}.json'for d in ['observations','deeper/native','late/native']]+[H/'data/lc'/t/f'{sec:03d}.json']
        chosen=next((f for f in candidates if f.is_file()and f.with_suffix('.npz').is_file()),None)
        if not chosen:chosen=next((f for f in candidates if f.is_file()),None)
        if not chosen:continue
        try:q=json.loads(chosen.read_bytes())
        except ValueError:continue
        if 'TICID'in q:
            if int(q['TICID'])!=int(t)or int(q['SECTOR'])!=sec:continue
            c=q.get('CDPP2_0',0);url=q['archive_url'];ds=q['archive_sha256'];ext=q['extracted_sha256'];crowd=q.get('CROWDSAP')
        else:
            if int(q['tic'])!=int(t)or int(q['sector'])!=sec or q.get('method')!='2min':continue
            c=0;url=q['url'];ds=q['sha256'];ext=q['extracted_sha'];crowd=q.get('crowd')
        if not ds or len(ds)!=64 or not url.endswith(r['file']):continue
        local=chosen.with_suffix('.npz');fmt='previous'if 'TICID'in q else 'outer'
        if not local.is_file():fallback[t]+=1
        tmag=float(stars[t]['tmag'])
        # Estimate point noise from a 2-hour combined precision or a conservative
        # broad-band proxy, required solely for ranking prospective fits.
        sig=max(300.,float(c)*math.sqrt(60.))if c and 10<num(c)<1.e5 else max(340.,900.*10**(.225*(tmag-10.)))
        by[t].append(dict(tic=t,sector=sec,origin=fmt,cache=(str(local.relative_to(H))if fmt=='previous'else str(local))if local.is_file()else '',archive_url=url,archive_sha256=ds,extracted_sha256=ext,crowd=crowd or 1.,sigma_ppm=sig))
    return by,res,fallback
def main():
    if (V/'lock.json').exists():raise FileExistsError
    stars={r['tic']:r for r in read('target_list.csv')if not r['name'].lower().startswith(('k2-','kepler-','epic ','koi-'))}
    bodies=catalogs(stars);vis,res,fallback=inventory(stars)
    print('targets',len(stars),'catalog',len(bodies),'2min',len(vis),'sectors',sum(map(len,vis.values())),'from archive',sum(fallback.values()))
    ranked=[];controls={'TOI-270 c','TOI-270 d','TOI-700 c','TOI-700 d','TOI-216.02','TOI-1266 b','TOI-1266 c'}
    for t,bb in bodies.items():
        x=stars[t];rad,mass,tmag,pin,pgh,pmax,pout=map(float,[x[k]for k in ['rad','mass','tmag','p_in','p_gh','p_max','p_out']])
        vv=vis[t]
        if len(vv)<2:continue
        for r in bb:
            if any(s in r['name'].lower() for s in ['kepler','k2-','koi-','epic']):continue
            p,d,h=r['period'],r['depth_ppm'],r['hours']
            n=len(vv)*22./p
            if n<5. or d<180. or d>50000.:continue
            sigma=np.median([a['sigma_ppm']for a in vv])
            k=math.sqrt(d*1.e-6)
            dur=60*h;ing=max(2.,dur*k)
            sigtime=math.hypot(.42,(sigma/d)*math.sqrt(ing))
            snr=d/sigma*math.sqrt(dur*.50)
            outer=[]
            for ratio in [2,1.5,4/3,5/4,3,2.5]:
                if pin*.94<p*ratio<pout*1.06 and p*ratio<=150.:outer.append(ratio)
            ctrl=r['name']in controls
            if not outer and not ctrl:continue
            first=any(z<=2 for z in outer)
            m1=1./(mass*332946.)
            # First-order 2:1, free eccentricity zero, 2 percent detuning.
            amp=1440*p*1.19*m1/(math.pi*2**(2./3.)*.02)
            target=amp*math.sqrt(n/2.)/sigtime
            rank=target*(1. if first else .23)*min(1.,snr/9.)*min(1.,n/15.)
            ranked.append(dict(**r,ratios=' '.join(f'{q:.5g}'for q in outer),timing_control=int(ctrl),n_bodies=len(bb),star_radius=rad,mass=mass,tmag=tmag,pin=pin,pgh=pgh,pmax=pmax,pout=pout,sectors=len(vv),missing=fallback[t],test_nominal=res[t],expected_count=round(n,1),per_transit=round(snr,2),time_min=round(sigtime,3),amp_earth=round(amp,3),score=round(rank,4)))
    ranked.sort(key=lambda r:-r['score'])
    write(V/'rank.csv',ranked);write(V/'bodies.csv',[b for t in bodies for b in bodies[t]])
    write(V/'available.csv.gz',[r for vv in vis.values()for r in vv])
    print('bodies',len(ranked),'hosts',len(set(x['tic']for x in ranked)))
    for v in ranked[:18]+[x for x in ranked[18:]if x['timing_control']]:
        print(*[str(v[k])[:12]for k in ['tic','name','period','ratios','per_transit','expected_count','time_min','score','sectors','missing','test_nominal']])
if __name__=='__main__':main()
