"""Inventory existing C5 or C6 discoveries and reserved C16–18 visits. Metadata only."""
from pathlib import Path
from collections import defaultdict
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import D,A,LOCK,sha,sample
from coherent_catalog import coordinates
from nearby_catalog import guard,prior_hits,sph,pin
from precision_catalog import active_rosters,TIMES
from rank_k2 import stellar,priors,bounds

DEST=D/'singlefold'
CONTROL={211579112,211331236,211916756}
SURVEYS=('everest','everest2')
KEYS=('epic','tid','Gaia','ra','dec')


def write(key,table):
    pin(DEST/(key+'.csv'),table.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode())


def potential():
    m=sample();s=stellar()
    rows=[]
    for source in SURVEYS:
        chosen=pd.read_csv(D/source/'sample.csv',dtype=str,keep_default_na=False)
        for r in chosen.itertuples():
            if r.train not in ('5','6')or r.test not in ('16','17','18'):continue
            e=int(r.epic);base=m[e];a=s.get(e,{})
            assert (int(r.train),)==base.train and (int(r.test),)==base.test
            z=priors(base,a)
            R,M,T,L=z['radius'],z['m'],z['teff'],z['L']
            hz=[365.256*(L/x)**.75/M**.5 for x in bounds(T)]
            def num(key,default=np.nan):return float(a.get(key)or default)
            rows.append(dict(epic=r.epic,tid=r.tid,Gaia=base.Gaia or a.get('GAIA',''),tm_name=base.tm_name,
                tic_gaia=a.get('GAIA',''),ra=num('ra',base.ra),dec=num('dec',base.dec),pmra=num('pmRA'),pmdec=num('pmDEC'),
                train=r.train,test=r.test,t=T,r=R,mass=M,lum=L,prv=hz[0],prg=hz[1],pmg=hz[2],pem=hz[3],
                dur_h=1.815*R*(hz[1]/M)**(1./3.),mag=base.mag,tmag=num('Tmag'),plx=num('plx'),e_plx=num('e_plx'),
                blend=num('contratio'),snr1=r.snr1,stellar=z['stellar'],flags=z['flags'],source=source,
                known=base.known,control=base.control))
    out=pd.DataFrame(rows).sort_values('epic').reset_index(drop=True)
    assert not out.epic.duplicated().any()
    assert {int(r.epic)for r in out.itertuples()if r.control}==CONTROL
    return out


def visits(root):
    found=defaultdict(set)
    def add(e,c,label):
        if str(c)in ('16','17','18'):found[str(int(e))].add(str(c)+'_'+label)
    for file in A.rglob('*'):
        rel=str(file.relative_to(A))
        match=re.search(r'(?<!\d)(2\d{8})[\/_-](?:mast_|ever_?|tpf_|pdc_?|c)?(1[678])(?!\d)',rel)
        if match:add(*match.groups(),'cache_'+rel.split('/')[0])
    for key,col in [('inputs.csv','code'),('blocked/inputs.csv','code'),('external/inputs.csv','code'),
                    ('latek/inputs.csv','camp'),('pdc_inputs.csv','code'),('nearby/receipts.csv','camp'),
                    ('optics/receipts.csv','campaign'),('precision/receipts.csv','train'),
                    ('everest/receipts.csv','camp'),('everest2/receipts.csv','camp')]:
        frame=pd.read_csv(D/key,dtype=str,keep_default_na=False)
        for e,c in zip(frame.epic,frame[col]):add(e,c,'ledger_'+key.replace('/','_'))
    for file in ('findings/secondary/211904757/controls/members.csv',
                 'findings/secondary/212609826/combined/detector_controls.csv'):
        for row in pd.read_csv(file,dtype=str).itertuples():add(row.epic,row.campaign,'detector')
    other=pd.read_csv(root/'outer/kbridge/inputs.csv',dtype=str)
    for row in other[other.mission=='K2'].itertuples():add(row.epic,row.visit,'outer')
    for e in (211756629,211840179,211693763,211716629,211904757,211705744,212072539,212154564,
              211718187,211410771,211423671,211908826,211934092):add(e,16,'prior_or_reserved')
    for e in (212563850,212563954,212621588,212609826):add(e,17,'prior_or_reserved')
    used=coordinates(pd.DataFrame([dict(epic=e,reasons='|'.join(sorted(v)))for e,v in sorted(found.items())]),root)
    return used


def table(p,cols=None):
    return pd.read_csv(p,dtype=str,keep_default_na=False,usecols=([k for k in cols if k]if cols else None))


def check(pre,root):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    m=potential();used=visits(root)
    details=dict(parent=LOCK,guards={},inventory='Local filenames and receipts. No archive measurements read.')
    checks=dict(epic=m.epic)
    checks['public_index'],details['references']=prior_hits(m,pre/'ref',root/'refs')
    reject=np.zeros(len(m),bool);external=reject.copy()
    def compare(label,source,cols,lim,k2,file=None):
        sep,dup,f=guard(m,source.copy(),cols,lim,TIMES)
        checks[label+'_arcsec']=sep;checks[label+'_ID']=dup
        (reject if k2 else external)[:] |= f
        details['guards'][label]=dict(radius_arcsec=lim,n=len(source),k2=k2,
            sha256=sha(file.read_bytes())if file else None)
    compare('K2_spent_or_reserved',used,KEYS,105.,True)
    for name,file,lim,cols in active_rosters(root):
        if name=='K2primary':continue
        k2=name.startswith('K2')or name.startswith('controls')or name=='outerK2'
        compare(name,table(file,cols),cols,105. if k2 else 300.,k2,file)
    for label,path in [('K2external',D/'external/sample.csv'),('K2_coherent',D/'coherent/sample.csv')]:
        compare(label,table(path,KEYS),KEYS,105.,True,path)
    for label,path in [('north','north/tables.csv'),('more','extension/deeper/stars.csv'),
                        ('giant','giant/stars.csv'),('mt','mt/stars.csv')]:
        file=root/'outer'/path
        cols=(None,'tic',None,'ra','dec')
        compare('outer_'+label,table(file,cols),cols,300.,False,file)
    quiet=root/'outer/quiet'
    active=table(quiet/'tables.csv')
    hosts=table(quiet/'hosts.csv')
    cat=hosts[hosts.host.isin(active.host)].copy()
    cat['tic']=cat.tic.str.replace('TIC ','',regex=False)
    cat['gaia']=cat.gaia.str.split().str[-1]
    compare('quiet',cat,(None,'tic','gaia','ra','dec'),300.,False,quiet/'tables.csv')
    master=table(D/'sample.csv')
    stars=stellar()
    master.loc[:,'Gaia']=[g or stars.get(int(e),{}).get('GAIA','')for e,g in zip(master.epic,master.Gaia)]
    compare('K2other',master[~master.epic.isin(m.epic)],KEYS,105.,True,D/'sample.csv')
    x=m[['ra','dec']].copy();tree=cKDTree(sph(x,'ra','dec'))
    minimum=np.full(len(m),np.inf)
    for dt in TIMES:
        q=x.copy()
        q['ra']+=dt*m.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(x.dec)))
        q['dec']+=dt*m.pmdec.fillna(0.)/3.6e6
        d,index=tree.query(sph(q,'ra','dec'),k=2,workers=1)
        d[index==np.arange(len(m))[:,None]]=np.inf
        minimum=np.minimum(minimum,np.rad2deg(2*np.arcsin(d.min(axis=1)/2.))*3600.)
    dup=np.zeros(len(m),bool)
    for field in ('tid','Gaia','tm_name'):
        dup|=((m[field]!='')&m[field].duplicated(False)).to_numpy()
    checks['pair_arcsec']=minimum;checks['pair_ID']=dup
    reject|=dup|(minimum<105.)
    path=pre/'data/index/targets.parquet'
    cat=pd.read_parquet(path,columns=['tic','ra','dec','n'])
    ids={p.stem for group in ('prep','lc','dv','tpf','focused','sparse')
         for p in (pre/'data'/group).iterdir()if p.stem.isdigit()}
    compare('TESSprior',cat[cat.tic.astype(str).isin(ids)],(None,'tic',None,'ra','dec'),300.,False,path)
    details['guards']['TESSprior']['id_sha256']=sha(('\n'.join(sorted(ids))+'\n').encode())
    external|=m.tid.isin(ids).to_numpy()
    checks['k2_excluded']=reject;checks['external_overlap']=external
    print('Potential',len(m),'K2 conflicts',int(reject.sum()),'external',int(external.sum()),
          'safe inter-instrument',int((~(reject|external)).sum()),'all reserved rows',len(used),flush=True)
    return m,used,pd.DataFrame(checks),details


def make(pre,root):
    m,used,checks,details=check(pre,root)
    DEST.mkdir(parents=True,exist_ok=True)
    write('potential',m);write('reservations',used);write('overlaps',checks)
    pin(DEST/'context.json',(json.dumps(details,indent=2)+'\n').encode())


if __name__=='__main__':make(*map(Path,sys.argv[1:]))
