"""Select and freeze C18 stress tests from discovery summaries. No reserve observations."""
from kb_series import K,star,roster,LOCK,read,digest
from kb_inventory import now,write
from pathlib import Path
import numpy as np, json, gzip, math, collections
A=K/'prospective'
def select():
    picks={}
    with gzip.open(K/'series.jsonl.gz','rb')as f:
        for line in f:
            a=json.loads(line)
            for name in ('discovery','guided'):
                for idx,r in enumerate(a[name]['screen']):
                    visits=[v for v in r['visits']if v[0]==218]
                    if not visits or r['tied'] or r['nvis']<3 or r['k2_n2']<1 or r['tess_n2']<2 or r['rr']>2.8:continue
                    if min(r['zc'],r['alt_z'])<4.4 or min(r['leave'],r['alt_leave'])<3.:continue
                    if r['raw_z']<3.5 or r['raw_leave']<3. or r['raw_fixed']<=0:continue
                    key=(r['epic'],int(r['sign']))
                    if key not in picks or r['rank']>picks[key]['rank']:picks[key]=dict(**r,source=name,index=idx)
    return picks
def clock(x):
    d=x['hours'];vis=json.loads(x['details'])
    sig=[];t=[]
    for ev in vis:
        sig.append(max(.08,.5*ev['cad_m']/60.,.4*d/max(1.,abs(ev['z1'])))/math.sqrt(max(.35,ev['cover']))/24.)
        t.append(ev['n'])
    X=np.c_[np.ones(len(t)),np.array(t)]
    M=np.linalg.inv(X.T@(X/np.square(sig)[:,None]))
    dep=np.mean([x['depthgp'],x['alt_dep']])
    dep_sd=max(x['sgp'],x['alt_err'],.5*abs(x['depthgp']-x['alt_dep']),dep*.20)
    return dict(epic=x['epic'],tic=x['tic'],label=x['host'],role='dip'if x['sign']==1 else'bright',sign=int(x['sign']),campaign=18,source=x['source'],idx=x['index'],epoch_bjd_tdb=x['epoch']+2457000.,period=x['p'],hours=d,depth_ppm=dep,depth_sigma=dep_sd,
                epoch_sigma=math.sqrt(M[0,0]),period_sigma=math.sqrt(M[1,1]),epoch_period_cov=M[0,1],rr=x['rr'],obs_rank=x['rank'])
def controls(e):
    h=star(e)
    for x in read(K/'k2_prior.csv'):
        if int(x['epic'])!=e or x['default_flag']!='1' or not x['pl_tranmid']:continue
        p=float(x['pl_orbper']);d=float(x['pl_trandur'] or 24.*.83*h.tau*p**(1./3.))
        depth=float(x['pl_trandep'])*1.e4 if x['pl_trandep'] else (float(x['pl_rade'])/(109.08*h.rad))**2*1.e6
        yield dict(epic=e,tic=h.tic,label=x['pl_name'],role='positive'if x['disposition']=='CONFIRMED' else'catalog_candidate',sign=1,campaign=18,source='nasa_k2',idx=-1,epoch_bjd_tdb=float(x['pl_tranmid']),period=p,hours=d,depth_ppm=depth,depth_sigma=.20*depth,
                   epoch_sigma=max(.001,abs(float(x['pl_tranmiderr1']or .001))),period_sigma=abs(float(x['pl_orbpererr1']or 0.)),epoch_period_cov=0.,rr=float(x['pl_rade']or 'nan'),obs_rank='')
def forecast(c):
    t=c['epoch_bjd_tdb'];p=c['period']
    for n in range(math.ceil((2458250.45-t)/p),math.floor((2458302.55-t)/p)+1):
        b=t+n*p;sd=math.sqrt(c['epoch_sigma']**2+2*n*c['epoch_period_cov']+(n*c['period_sigma'])**2)
        yield dict(epic=c['epic'],role=c['role'],label=c['label'],campaign=18,period=p,n=n,center_bjd_tdb=b,timing_sigma_days=sd,duration_hours=c['hours'],depth_ppm=c['sign']*c['depth_ppm'],depth_sigma_ppm=c['depth_sigma'])
def plan():
    roster();picks=select();clocks=[clock(x)for k,x in sorted(picks.items())]
    epics={x['epic']for x in clocks}
    available={int(x['epic'])for x in read(K/'k2.csv')if x['role']=='reserve'and x['product']=='18'}
    assert epics<=available
    for e in sorted(epics):clocks.extend(controls(e))
    epochs=[x for c in clocks for x in forecast(c)]
    return clocks,epochs
def main():
    if (A/'freeze.json').exists() or (K/'tests').exists():raise ValueError('already sealed')
    summary=json.loads((K/'summary.json').read_bytes())
    for f,h in summary['file_digests'].items():assert digest(K/f)==h
    clocks,epochs=plan()
    for c in clocks:print(c['role'],c['epic'],c['label'],round(c['period'],8),round(c['depth_ppm'],1),flush=True)
    assert collections.Counter(x['role']for x in clocks)=={'dip':2,'bright':1,'positive':3,'catalog_candidate':1}
    write('prospective/clocks.csv',clocks);write('prospective/epochs.csv',epochs)
    files=[Path(n) for n in ('acquire.py','search.py','native.py','deep_scan.py','deep_inventory.py','deep_rank.py','deep_kernel.py','triage.py','transit_kernel.cpp','late_kernel.py','tglc.py','fallback.py','timetable.csv','prior_art.py')]
    files+=[Path(n)for n in ('kb_fetch.py','kb_series.py','kb_refs.py','kb_supp.py','kb_scan.py','kb_rescore.py','kb_controls.py','kb_anchor.py','kb_guided.cpp','kb_guided.py','kb_alias.py','kb_g9.py','kb_stress.py','kb_collect.py','kb_lock.py','kb_test.py')]
    files+=[K/'roster.json',K/'summary.json',A/'protocol.md',A/'clocks.csv',A/'epochs.csv']
    files+=[K/f for f in summary['file_digests']]
    doc=dict(utc=now(),roster_sha256=LOCK,files={str(f):digest(f)for f in files},reserved_products=[dict(epic=e,campaign=18)for e in sorted(set(x['epic']for x in clocks))],units='days, BJD TDB, duration in hours and flux in ppm',scope='Prospective falsification only. Neither dimming passed the main screen. No claim of novelty, significance, or size eligibility.')
    (A/'freeze.json').write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')
    print('frozen',len(files),len(clocks),len(epochs),digest(A/'freeze.json'))
if __name__=='__main__':main()
