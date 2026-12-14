"""Record public identifier matches and extract orbital ephemerides without any follow-up time series."""
from pathlib import Path
from ch_inventory import read,write,C as K,now,digest
import os, re, math, csv, zipfile, collections, json, hashlib
import pyarrow.parquet as pq
root=Path(os.environ['HIST']);ref=root/'ref';results=root/'results'
def run():
    if (K/'prospective/freeze.json').exists():raise ValueError('locked')
    st={x['tic']:dict(**x,epic='',gaia='') for x in read(K/'hosts.csv')}
    gaia=collections.defaultdict(set)
    for v in read(root/'results/ps_compact.csv'):
        if v['tic']in st and v['gaia_dr3_id']:gaia[v['tic']].add(v['gaia_dr3_id'].split()[-1])
    for v in read(ref/'nasa_ps.dat'):
        t=v['tic_id'].replace('TIC ','').strip()
        if t in st:
            for n in ['gaia_dr2_id','gaia_dr3_id']:
                if v.get(n):gaia[t].add(v[n].split()[-1])
    for t in st:st[t]['gaia']=' '.join(sorted(gaia[t]))
    write('aliases.csv',[dict(tic=t,name=r['name'],cheops_name=r['obs_names'],gaia=r['gaia'])for t,r in st.items()])
    ids={a:r['tic'] for r in st.values() for a in [r['tic'],*r['gaia'].split()] if len(a)>4}
    refs=[];hits=[];meta={}
    def log(k,p,source=''):
        m=dict(sha256=digest(p),filesize=p.stat().st_size,url=source)
        for a in [p.with_suffix('.json'),Path(str(p)+'.json'),Path(str(p)+'.meta'),p.with_suffix('.meta.json')]:
            if a.is_file() and a!=p:
                u=json.loads(a.read_bytes())
                if 'sha256'in u and m['sha256']!=u['sha256']:raise ValueError(p)
                if 'url'in u:m['url']=u['url']
                break
        meta[k]=m
    def append(t,source,p,e=None,d=None,label=''):
        if t not in st:return
        try:p=float(p)
        except (TypeError,ValueError):return
        if not math.isfinite(p)or p<=.08:return
        try:e=float(e)
        except (TypeError,ValueError):e=float('nan')
        if e>2.4e6:e-=2457000.
        try:d=float(d)
        except (TypeError,ValueError):d=float('nan')
        refs.append(dict(tic=t,source=source,p=p,e=e if abs(e)<25000 else '',width=d if .2<d<24 else '',name=label or ''))
    def scan(key,name,data):
        # Identify exact numeric tokens, including TIC, and all Gaia IDs.
        found=set()
        for m in re.finditer(rb'(?<![0-9])([0-9]{5,20})(?![0-9])',data):
            ident=m[1].decode();t=ids.get(ident)
            if not t or ident in found:continue
            found.add(ident)
            hits.append(dict(tic=t,source=key,filename=name,token=ident))
    for label,p,src in [('H',Path('h_exoplanets_zenodo.zip'),'https://doi.org/10.5281/zenodo.24033274'),('Exofinder',Path('../ffi/repository/exo_records.zip'),''),('Skydex',Path('../ffi/repository/sky_records.zip'),'')]:
        log(label,p,src);n=0
        with zipfile.ZipFile(p)as z:
            for a in z.infolist():
                if a.is_dir()or Path(a.filename).suffix.lower()not in ('.md','.txt','.csv','.json','.py','.tsv','.html','.ipynb','.tex','.rst','.bib','.yaml'):continue
                n+=1;scan(label,a.filename,a.filename.encode()+b'\n'+z.read(a))
        meta[label]['text_files']=n
        print(label,n,len(hits),flush=True)
    for label in ('candidate_table','tce_table'):
        p=Path('../refs/lastovka')/(label+'.txt');log(label,p);scan(label,p.name,p.read_bytes())
    fields=[('nasa_ps',ref/'nasa_ps.dat','tic_id','pl_orbper','pl_tranmid','pl_trandur','pl_name'),
            ('nasa_toi',ref/'nasa_toi.dat','tid','pl_orbper','pl_tranmid','pl_trandurh','toi'),
            ('exo_toi',ref/'exo_toi.dat','TIC ID','Period (days)','Epoch (BJD)','Duration (hours)','TOI'),
            ('exo_ctoi',ref/'exo_ctoi.dat','TIC ID','Period (days)','Transit Epoch (BJD)','Duration (hrs)','CTOI'),
            ('published',results/'known.csv','tic','pl_orbper','t0','pl_trandur','pl_name'),
            ('RAVEN_K2',results/'external.csv','tic','pl_orbper','t0','','source'),
            ('ExoFOP_models',results/'submitted_parameters.csv','tic','per','epoch','dur','name'),
            ('eumemic',ref/'eumemic_candidates_allsky.csv','TIC','P_d','T0_BJD','T14_h','tier'),
            ('tschudi',ref/'ephemerides_2026-11.csv','tic','P','T_ref','',''),
            ('screen',ref/'inversion_readout_real_new_2026-11.csv','tic_id','period_days','','',''),
            ('ps_compact',results/'ps_compact.csv','tic','pl_orbper','pl_tranmid','pl_trandur','pl_name'),
            ('outer',Path('catalog.csv'),'tic','p','e','width','name'),
            ('outer_reference',Path('reference_periods.csv'),'tic','p','e','','ref')]
    for label,p,idk,period,epoch,duration,name in fields:
        log(label,p);seen=set()
        with p.open(encoding='utf-8-sig')as f:
            for v in csv.DictReader(f):
                t=str(v[idk]).replace('TIC ','').strip()
                if t not in st:continue
                if t not in seen:
                    hits.append(dict(tic=t,source=label,filename=p.name,token=t));seen.add(t)
                append(t,label,v.get(period),v.get(epoch),v.get(duration),v.get(name))
        print(label,len(seen),flush=True)
    controls=[]
    for x in read(results/'ps_compact.csv'):
        if x['tic'] in st and x['tran_flag']=='1'and x['pl_tranmid'] and x['pl_orbper']:
            controls.append({k:x[k]for k in ['tic','pl_name','pl_orbper','pl_tranmid','pl_trandur','depth','pl_rade']})
    write('controls.csv',controls)
    p=root/'data/index/events.parquet';log('SPOC_TCE',p)
    data=pq.read_table(p,columns=['tic','period','time0bt'],use_threads=False,filters=[('tic','in',list(map(int,st)))])
    for r in data.to_pylist():append(str(r['tic']),'SPOC_TCE',r['period'],r['time0bt'])
    dedup={tuple(r.values()):r for r in refs}
    write('published.csv',list(dedup.values()))
    write('identifier_hits.csv',hits)
    m=dict(utc=now(),inputs=meta,hits=dict(collections.Counter(r['source']for r in hits)),records=len(dedup),
           note='Numeric ID filter and orbital metadata only. No negative is novelty evidence. Must still check aliases, raw ExoFOP and uploaded files, ADS and literature per live signal.')
    (K/'catalog_check.json').write_text(json.dumps(m,indent=2,sort_keys=True)+'\n')
    print(m['hits'],m['records'],flush=True)
if __name__=='__main__':run()
