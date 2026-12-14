"""Census of all K2 TESS-ID crossmatches with public planets or imaging.

Catalogs and product metadata only. This census does not assign any data.
Current survey reservations take precedence even when an object was not observed.
"""
import csv,io,json,sys,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from acquire import A,D,sha
from nearby_catalog import pin,guard
from precision_catalog import active_rosters,TIMES
from singlefold_catalog import table,KEYS,visits
from rank_k2 import bounds

DEST=D/'host_inventory'
LABELS={'Speckle','AO','Lucky'}


def store(name,df):
    body=df.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode()
    pin(DEST/(name+'.csv.gz'),gzip.compress(body,mtime=0,compresslevel=6))


def highres():
    # The exact 1-column ID plus four observation descriptors used by
    # optics_plan.py, extracted from the same signed source.
    path=Path('tmp/fop_static.csv')
    src=json.loads((D/'optics/source.json').read_bytes())
    if path.is_file():
        meta=json.loads(path.with_suffix('.json').read_bytes())
        assert meta['response']==src['sha256'] and meta['filtered']==sha(path.read_bytes())
        h=pd.read_csv(path,dtype=str,keep_default_na=False)
    else:
        import requests
        resp=requests.get(src['url'],timeout=(10,80));resp.raise_for_status()
        if sha(resp.content)!=src['sha256']:raise ValueError('The public table changed. Use the frozen subset.')
        h=pd.read_csv(io.BytesIO(resp.content),dtype=str,keep_default_na=False,usecols=src['columns'])
    h=h[h['Image Type'].isin(LABELS)]
    return h.groupby('TIC ID').Instrument.agg(lambda v:'|'.join(sorted(set(v)))).rename('imaged')


def inventory():
    c=pd.read_csv(A/'k2pandc.csv',dtype=str,keep_default_na=False)
    c=c[(c.default_flag=='1')&c.disposition.isin(['CONFIRMED','CANDIDATE'])].copy()
    c['epic']=c.epic_hostname.str.extract(r'(\d{9})')
    c['tid']=c.tic_id.str.extract(r'(\d+)')
    c['Gaia']=c.gaia_dr3_id.str.extract(r'(\d{8,})')
    names=c.groupby('epic')
    known=names[['tid','Gaia','hostname']].first().rename(columns={'tid':'catalog_tid'})
    known['clocks']=names.pl_name.size()
    known['confirmed']=c[c.disposition=='CONFIRMED'].groupby('epic').pl_name.size()
    for k in ['st_rad','st_mass','st_teff','sy_kepmag','sy_tmag','sy_pmra','sy_pmdec']:
        if k not in c.columns:continue
        v=pd.to_numeric(c[k],errors='coerce')
        known[k]=v.groupby(c.epic).median()
    known['periods']=names.pl_orbper.agg('|'.join)
    x=pd.read_csv(A/'k2ticxmatch_20210831.csv.gz',dtype=str,keep_default_na=False)
    x=x[x.epic.str.fullmatch(r'\d{9}')].copy()
    x['ambiguous']=x.tid.duplicated(False)
    h=highres();x['imaged']=x.tid.map(h).fillna('')
    x=x[x.epic.isin(known.index)|x.imaged.ne('')].copy()
    x=x.set_index('epic').join(known)
    x['clocks']=x.clocks.fillna(0).astype(int);x['confirmed']=x.confirmed.fillna(0).astype(int)
    x['identity_risk']=x.ambiguous|((x.catalog_tid.fillna('')!='')&(x.catalog_tid!=x.tid))
    if not 'Gaia'in x:x['Gaia']=''
    x.Gaia=x.Gaia.fillna('')
    for k in ('pmra','pmdec'):
        x[k]=x.get('sy_'+k,np.nan)
    n=pd.read_csv(A/'nasa_k2.csv',dtype=str,keep_default_na=False)
    n=n[n.epic_number.isin(x.index)]
    n=n[n.k2_campaign_str.isin([str(z)for z in range(1,19)if z!=9])]
    for f in ['k2_rad','k2_mass','k2_teff','k2_kepmag']:n[f]=pd.to_numeric(n[f],errors='coerce')
    b=n.groupby('epic_number')
    v=b[['k2_rad','k2_mass','k2_teff','k2_kepmag']].median()
    v['camps']=b.k2_campaign_str.agg(lambda u:' '.join(sorted(set(u),key=int)))
    v['visits']=b.k2_campaign_str.nunique()
    x=x.join(v)
    x['visits']=x.visits.fillna(0).astype(int)
    for key,u,w in [('r','st_rad','k2_rad'),('m','st_mass','k2_mass'),('t','st_teff','k2_teff'),('kp','sy_kepmag','k2_kepmag')]:
        x[key]=x[u].fillna(x[w])
    x['L']=x.r**2*(x.t/5772.)**4
    x['inner']=[365.256*(l/bounds(t)[0])**.75/m**.5 if 0<m<2. and 2100<t<7200 and l>0 else np.nan
                for l,m,t in zip(x.L,x.m,x.t)]
    x['ra']=x.ra.astype(float);x['dec']=x.dec.astype(float)
    x=x.reset_index()
    print('Input candidates with no 9-digit EPIC',c.epic.isna().sum(),flush=True)
    print('EPICs missing in TIC xmatch',len(known.index.difference(x.epic)),flush=True)
    print('Union, candidates, multis, imaged',len(x),sum(x.clocks>0),sum(x.clocks>1),sum(x.imaged!=''),flush=True)
    return x


def geometry(m):
    import tess_stars2px as point
    x=m.ra+6.5*m.pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(m.dec)))
    y=m.dec+6.5*m.pmdec.fillna(0)/3.6e6
    g=point.tess_stars2px_function_entry(m.epic.astype(int).to_numpy(),x.to_numpy(),y.to_numpy())
    b=pd.DataFrame(dict(epic=g[0],sector=g[3],camera=g[4],ccd=g[5],col=g[6],row=g[7]))
    b=b[b.sector.between(1,110)&b.col.between(57,2081)&b.row.between(13,2037)].copy()
    b['epic']=b.epic.astype(str)
    return b


def apply_masks(pre,root,x):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    current=visits(root)
    fields={};summary={}
    def use(label,y,cols,p=None,limit=300.):
        sep,dup,veto=guard(x,y.copy(),cols,limit,TIMES)
        fields[label]=veto;fields[label+'_arcsec']=sep;fields[label+'_duplicate']=dup
        summary[label]=dict(n=len(y),sha256=sha(p.read_bytes())if p else None,limit=limit,blocked=int(veto.sum()))
    use('prior',current,KEYS)
    for name,f,lim,cols in active_rosters(root):use(name,table(f,cols),cols,f)
    assert '467929202'in set(table(root/'outer/target_list.csv').tic)
    ng=root/'ttv/ngts/potential.csv'
    potential=table(ng)
    assert len(potential)==509
    use('NGTS',potential,(None,None,'source_id','ra','dec'),ng,315.)
    ng=root/'ttv/horizons/controls.csv'
    names={'TOI-700','TOI-4559','TOI-712','TOI-4662','NGTS-4','TOI-470','NGTS-1'}
    controls=table(ng);controls=controls[controls.hostname.isin(names)].copy()
    assert set(controls.hostname)==names
    controls['gaia']=controls.gaia_dr3_id.str.split().str[-1]
    use('NGTS_controls',controls,(None,'tic','gaia','ra','dec'),ng,315.)
    for label,path in [('K2extra',D/'external/sample.csv'),('K2single',D/'singlefold/sample.csv'),
                       ('K2coherent',D/'coherent/sample.csv'),('K2m67',D/'m67/sample.csv')]:
        use(label,table(path,KEYS),KEYS,path)
    for label,path in [('north','north/tables.csv'),('more','extension/deeper/stars.csv'),
                       ('giant','giant/stars.csv'),('mt','mt/stars.csv'),
                       ('KPF','kpf/hosts.csv'),('PFS','pfs/hosts.csv')]:
        f=root/'outer'/path
        cols=(None,'tic',None,'ra','dec')
        z=table(f,cols);z.tic=z.tic.str.replace('TIC ','',regex=False)
        use(label,z,cols,f)
    q=root/'outer/quiet';ids=table(q/'tables.csv');hosts=table(q/'hosts.csv')
    z=hosts[hosts.host.isin(ids.host)].copy()
    z['tic']=z.tic.str.replace('TIC ','',regex=False);z['gaia']=z.gaia.str.split().str[-1]
    use('quiet',z,(None,'tic','gaia','ra','dec'),q/'tables.csv')
    f=pre/'data/index/targets.parquet'
    y=pd.read_parquet(f,columns=['tic','ra','dec','n'])
    ids={p.stem for group in ('prep','lc','dv','tpf','focused','sparse')
         for p in (pre/'data'/group).iterdir()if p.stem.isdigit()}
    use('TESSprior',y[y.tic.astype(str).isin(ids)],(None,'tic',None,'ra','dec'),f)
    x['two_min']=x.tid.map(y.set_index(y.tic.astype(str)).n).fillna(0).astype(int)
    summary['TESSprior']['id_sha256']=sha(('\n'.join(sorted(ids))+'\n').encode())
    checks=pd.DataFrame(fields)
    x['overlap']=checks[list(summary)].any(axis=1)|x.tid.isin(ids)
    x['exclusions']=['|'.join(k for k in summary if row[k])for row in checks.to_dict('records')]
    checks['epic']=x.epic
    return x,checks,current,summary


def screen(pre,root,debug=False):
    x=inventory()
    x,checks,current,summary=apply_masks(pre,root,x)
    positions=geometry(x)
    x['geometric']=x.epic.map(positions.groupby('epic').sector.nunique()).fillna(0).astype(int)
    x['possible']=(~x.overlap)&(~x.identity_risk)&(x.visits>0)&((x.visits>1)|(x.geometric>0))
    tags={'all':x.index.notna(),'multi':x.clocks>1,'catalog_imaged':(x.clocks>0)&(x.imaged!=''),
          'other_imaged':(x.clocks==0)&(x.imaged!='')}
    for k,t in tags.items():
        q=x[t & x.possible]
        print(k,'available',len(q),'with repeated K2',sum(q.visits>=2),'with two-minute',sum(q.two_min>0),
              'cool',sum(q.t<4700),'unknown T',sum(q.t.isna()),'at most 85d',sum(q.inner<=85))
    q=x[x.possible & ((x.inner<96)|(x.r<.7)|(x.t<4650))].sort_values(['visits','geometric','clocks','inner'],ascending=[False,False,False,True])
    print(q[['epic','tid','clocks','hostname','imaged','camps','two_min','geometric','r','m','t','kp','inner']].round(3).head(37).to_string(index=False))
    if debug:
        x.to_csv('tmp/host_inventory.csv',index=False)
        return
    DEST.mkdir(exist_ok=True,parents=True)
    for name,frame in [('census',x),('positions',positions),('guards',checks),('older',current)]:
        store(name,frame)
    pin(DEST/'summary.json',(json.dumps(summary,indent=2)+'\n').encode())


if __name__=='__main__':screen(Path(sys.argv[1]),Path(sys.argv[2]),'--debug'in sys.argv)
