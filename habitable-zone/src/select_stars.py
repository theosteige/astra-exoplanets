"""Select a nearby M dwarf sample from GCNS + MIT lists + MAST 2-min inventory.
Sectors identified before discovery. Avoid inputs previously searched in this project.
"""
from pathlib import Path
import os, re, hashlib, json, time, gzip
import numpy as np,pandas as pd
BASE=Path(os.environ.get("PREV","previous"))
IDX=BASE/'data/index'
OUT=Path('survey')
def hz_bound(t):
    # Kopparapu+ 2014, 1 Earth mass conservative runaway; optimistic endpoints common to masses.
    coeff=np.array([[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],
          [1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],
          [.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],
          [.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]])
    return np.polynomial.polynomial.polyval(np.asarray(t)-5780.,coeff.T)
def calc(d):
    # Rough screening only. Use deliberately broad guard margins with later per-star SED checks.
    t=np.interp(d.color,[1.3,1.7,2.,2.25,2.5,2.75,3.,3.2,3.5,3.8,4.2,4.75,5.2],
                       [4300,3930,3700,3530,3425,3320,3205,3130,3030,2930,2800,2640,2500])
    d['ts']=t
    d['lum']=d.rad**2*(t/5772)**4
    for s,name in zip(hz_bound(t),['rv','rg','mg','em']):
        d['p'+name]=365.256*(d.lum/s)**.75/np.sqrt(d.mass)
    d['td']=24*.07562*d.rad/d.mass**(1/3)*d.prg**(1/3)
    d['hzmin']=np.maximum(2.2,.77*d.prv)
    d['hzmax']=np.minimum(145.,1.25*d.pem)
    d['d1']=1.e6/(109.076*d.rad)**2
    d['hrnoise']=np.hypot(55.,190*10**(.233*(d.tmag-10))*(1+.10*10**(.25*(d.tmag-12))))
    d['zs']=d.d1/d.hrnoise*np.sqrt(d.n*.8*20/d.prg*.83*d.td)
    return d
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def hold(ss):
    # Keep extreme times in the discovery data. Reserve interleaved whole visits to minimize extrapolation.
    n=len(ss)
    if n<3:return []
    nh=max(1,round(n*.22))
    return sorted([ss[round(j*(n-1)/(nh+1))] for j in range(1,nh+1)])
def main():
    print(time.strftime('%FT%TZ',time.gmtime()),flush=True)
    d=pd.read_parquet(IDX/'local.parquet')
    done=pd.read_csv(BASE/'results/search_cohorts.csv')
    controls=[271971130,52005579,198485881,44898913,150428135,420112589,235678745]
    elig=(d.n>=2)&(d.rad.between(.084,.553))&(d.mk.between(4.5,10.45))&(d.color.between(1.66,4.9))&(d.mass.between(.075,.65))&(d.ipd_frac_multi_peak<=4)&(d.ruwe<1.44)&(d.gcns_prob>.5)&(d.k_msig_2mass<.12)&(d.wd_prob<.2)&(d.sep<1.8)&(abs(d.phot_g_mean_mag-d.tmag-.45*d.color)<.7)&(d.tmag<16.4)
    prev=d.tic.isin(done.tic)|d.source_id.isin(d[d.tic.isin(done.tic)].source_id)
    prior=(d.known|d.eumemic|d.external|d.tschudi)
    print('first filters',elig.sum(),'previous',(elig&prev).sum(),'catalogued',(elig&prior).sum())
    sel=(elig&~prev&~prior)|d.tic.isin(controls)
    x=d[sel].sort_values('sep').drop_duplicates('source_id').copy()
    x=calc(x)
    x['group']=np.select([x.tic.isin(controls),x.n>=3],['control','split'],default='pair')
    # Automated TCEs are public measurements, flagged explicitly for review, never called undisclosed detections.
    events=pd.read_parquet(IDX/'events.parquet', columns=['tic','period','depth','duration','num_transits','model_snr','time0bt','dicco_msky','begin','end'])
    q=events.merge(x[['tic','rad','hzmin','hzmax','td','prg','ntce','n','group']],on='tic')
    q['rp']=np.sqrt(q.depth.clip(lower=0.)*1e-6)*109.076*q.rad
    q['dr']=q.duration/(q.td*(q.period/q.prg)**(1/3))
    q=q[q.period.between(q.hzmin,q.hzmax)&q.rp.between(.35,2.85)&q.dr.between(.4,1.5)&(q.num_transits>=2)]
    q.sort_values('model_snr',ascending=False).to_csv(OUT/'automated.csv',index=False)
    x['auto']=x.tic.isin(q.tic)
    # Prioritize discovery reach, earlier independent checks, target isolation and recent visits.
    x['score']=np.log(np.minimum(17.,x.zs))+.6*np.log(np.minimum(x.n-1,6))+.18*(x.n>=4)+.21*(x.late96>=1)+.15*(x.late96>=2)+.2*(x.secmax>=104)-.15*np.log1p(x.ntce) + 1.05*x.auto-.14*(x.tmag-12)-.24*(x.ruwe>1.22)+.32*(x.harps_sep<2)+.3*(x.cls_sep<4)-.14*np.log(x.n)
    x['score']+=100*(x.group=='control')
    x=x.sort_values('score',ascending=False).reset_index(drop=True)
    keep='tic group source_id n ra16 dec16 pmra pmdec parallax name_2mass tmag rad mass mk color ruwe secmin secmax ntce auto late96 ts lum prv prg pmg pem td hzmin hzmax d1 hrnoise zs score'.split()
    x=x[keep].copy()
    print(x.groupby(['group','auto']).n.agg(['sum','size']))
    print(q[q.group!='control'].nlargest(12,'model_snr').round(3).to_string(index=False))
    visits=[]
    for p in sorted(IDX.glob('s????.parquet')):
        v=pd.read_parquet(p,columns=['tic','sector','file'])
        visits.append(v[v.tic.isin(x.tic)])
    v=pd.concat(visits,ignore_index=True)
    assert v.sector.max()==109 and v.tic.nunique()==len(x)
    g=v.groupby('tic').sector.agg(list)
    x['sectors']=x.tic.map(g.apply(lambda l:' '.join(map(str,sorted(l)))))
    x['reserve']=x.tic.map(g.apply(lambda l:' '.join(map(str,hold(sorted(l))))))
    v['reserved']=[s in hold(g[t])for t,s in zip(v.tic,v.sector)]
    assert np.all(x.tic.map(g.apply(len))==x.n)
    x.to_csv(OUT/'stars.csv',index=False)
    v.to_csv(OUT/'visits.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    for name in ['stars.csv','visits.csv.gz','automated.csv']:
        print(name,sha(OUT/name))
    dig={str(p):sha(p)for p in [Path(__file__).relative_to(Path.cwd()),OUT/'stars.csv',OUT/'visits.csv.gz',OUT/'automated.csv',IDX/'local.parquet',IDX/'events.parquet',BASE/'results/search_cohorts.csv',Path('refs/manif0')]}
    (OUT/'sample.lock.json').write_text(json.dumps(dict(utc=time.strftime('%FT%TZ',time.gmtime()),hashes=dig),indent=2))
if __name__=='__main__':main()
