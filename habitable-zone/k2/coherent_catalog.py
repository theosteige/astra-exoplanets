"""Construct a C5 + C18 discovery / C16 guard from allocation metadata only.

This optional stage records aggregate cross-matches against concurrent
projects. The selection replay uses the released tables only. The local
inventory reads directory names, never measurements.
"""
from pathlib import Path
from collections import Counter
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from acquire import sample,sha,LOCK,A,D
from rank_k2 import priors,stellar,bounds
from nearby_catalog import guard,prior_hits,pin,sph
from precision_catalog import active_rosters,TIMES

DEST=D/'coherent'


def write(path,frame):
    pin(DEST/path,frame.to_csv(index=False,float_format='%.13g',lineterminator='\n').encode())


def static():
    catalog=sample(); stars=stellar()
    tags={}
    for source in ['everest','everest2','optics']:
        tab=pd.read_csv(D/source/'sample.csv')
        for row in tab.itertuples():
            if row.train=='5 18' or str(row.train)=='5 18':
                tags[row.epic]=source
    rows=[]
    for e,r in catalog.items():
        if r.train!=(5,18) or r.test!=(16,):continue
        st=stars.get(e,{})
        info=priors(r,st)
        def num(key,fallback=np.nan):
            return float(st.get(key) or fallback)
        R,M,T,L=info['radius'],info['m'],info['teff'],info['L']
        zone=[365.256*(L/x)**.75/M**.5 for x in bounds(T)]
        rows.append(dict(epic=str(e),tid=str(r.tid),Gaia=r.Gaia or st.get('GAIA',''),tm_name=r.tm_name,ra=num('ra',r.ra),
                         dec=num('dec',r.dec),pmra=num('pmRA'),pmdec=num('pmDEC'),tic_gaia=st.get('GAIA',''),
                         t=T,r=R,mass=M,lum=L,prv=zone[0],prg=zone[1],pmg=zone[2],pem=zone[3],
                         dur_h=1.815*R*(zone[1]/M)**(1./3.),mag=r.mag,tmag=num('Tmag'),
                         parallax=num('plx'),error=num('e_plx'),blend=num('contratio'),
                         flags=info['flags'],stellar=info['stellar'],source=tags.get(e,''),
                         known=r.known=='True',control=r.control,train='5 18',test='16'))
    assert len(rows)==664
    return pd.DataFrame(rows).sort_values('epic').reset_index(drop=True)


def inventory(root):
    # A C16 reference in *any* of the directory's download basenames or
    # keyed ledger counts as spent, regardless of file suffix or status.
    ids={}
    def tag(e,label):
        ids.setdefault(str(int(e)),set()).add(label)
    def ledger(file,field,label):
        frame=pd.read_csv(file,dtype=str,keep_default_na=False)
        for e in frame.loc[frame[field]=='16','epic']:tag(e,label)
    for path in A.rglob('*'):
        fragment=str(path.relative_to(A))
        hit=re.search(r'(?<!\d)(2\d{8})[\/_-](?:mast_|ever_?|tpf_|pdc_?|c)?16(?!\d)',fragment)
        if hit:
            tag(hit.group(1),'cache_'+fragment.split('/')[0])
    for directory,code in [('', 'code'),('blocked','code'),('external','code'),('latek','camp')]:
        ledger(D/directory/'inputs.csv',code,'assigned_'+(directory or 'primary'))
    ledger(D/'pdc_inputs.csv','code','pdc')
    ledger(D/'optics/receipts.csv','campaign','optics')
    ledger(D/'nearby/receipts.csv','camp','nearby')
    ledger(D/'precision/receipts.csv','train','precision')
    ledger(Path('findings/secondary/211904757/controls/members.csv'),'campaign','detector')
    other=pd.read_csv(root/'outer/kbridge/inputs.csv',dtype=str)
    for e in other.loc[(other.mission=='K2')&(other.visit=='16'),'epic']:tag(e,'parallel_K2')
    for e in (211756629,211840179,211693763,211716629,211904757,211705744,212072539,212154564):
        tag(e,'prior_work')
    return pd.DataFrame([dict(epic=e,reasons='|'.join(sorted(tags))) for e,tags in sorted(ids.items())])


def coordinates(spent,root):
    pieces=[]
    for path,a,b in [(D/'sample.csv','tid','Gaia'),(D/'blocked/sample.csv','tid','Gaia'),
                     (D/'external/sample.csv','tid','Gaia'),(D/'latek/sample.csv','tid','Gaia'),
                     (D/'nearby/sample.csv','tid','Gaia'),(root/'outer/kbridge/eligible.csv','tic','gaia')]:
        x=pd.read_csv(path,dtype=str,keep_default_na=False,usecols=['epic',a,b,'ra','dec'])
        pieces.append(x.rename(columns={a:'tid',b:'Gaia'}))
    for path in ['findings/secondary/211904757/controls/members.csv',
                 'findings/secondary/212609826/combined/detector_controls.csv']:
        x=pd.read_csv(path,dtype=str,usecols=['epic','ra','dec'])
        pieces.append(x.assign(tid='',Gaia=''))
    tic=pd.read_csv(A/'k2ticxmatch_20210831.csv.gz',dtype=str,usecols=['epic','tid','ra','dec'])
    pieces.append(tic[tic.epic.isin(spent.epic)].assign(Gaia=''))
    q=pd.concat(pieces,ignore_index=True).drop_duplicates('epic')
    result=spent.merge(q,how='left',on='epic',validate='one_to_one')
    stars=stellar()
    result.loc[:,'Gaia']=[g or stars.get(int(e),{}).get('GAIA','')for g,e in zip(result.Gaia,result.epic)]
    if result.ra.isna().any():
        raise ValueError(result[result.ra.isna()].epic.tolist())
    return result


def prepare(pre,root):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    DEST.mkdir(parents=True,exist_ok=True)
    m=static();write('potential.csv',m)
    used=coordinates(inventory(root),root)
    write('c16_inventory.csv',used)
    details=dict(parent=LOCK,inventory='IDs and filenames only, no light-curve values',guards={})
    checks=dict(epic=m.epic)
    checks['public_index'],details['references']=prior_hits(m,pre/'ref',root/'refs')
    veto=np.zeros(len(m),bool)
    ext=np.zeros(len(m),bool)
    def record(label,cat,cols,lim,k2,source=None):
        dist,dup,bad=guard(m,cat.copy(),cols,lim,TIMES)
        checks[label+'_arcsec']=dist;checks[label+'_ID']=dup
        target=veto if k2 else ext
        target|=bad
        details['guards'][label]=dict(limit=lim,rows=len(cat),k2=k2,
                            sha256=sha(source.read_bytes()) if source else None)
        print(label,int(bad.sum()),int(veto.sum()),int(ext.sum()),flush=True)
    keys=('epic','tid','Gaia','ra','dec')
    record('C16',used,keys,105.,True,DEST/'c16_inventory.csv')
    for label,path,lim,cols in active_rosters(root):
        if label=='K2primary':continue
        cat=pd.read_csv(path,dtype=str,keep_default_na=False,usecols=[k for k in cols if k])
        k2=label.startswith('K2') or label.startswith('controls') or label=='outerK2'
        record(label,cat,cols,105. if k2 else 300.,k2,path)
    path=D/'external/sample.csv'
    record('K2external',pd.read_csv(path,dtype=str,keep_default_na=False),keys,105.,True,path)
    path=D/'sample.csv'
    master=pd.read_csv(path,dtype=str,keep_default_na=False)
    stars=stellar()
    master.loc[:,'Gaia']=[g or stars.get(int(e),{}).get('GAIA','')for g,e in zip(master.Gaia,master.epic)]
    outside=master[~master.epic.isin(m.epic)]
    record('K2other',outside,keys,105.,True,path)
    # A target is not a contaminant of itself, so remove its own row.
    positions=m[['ra','dec']].copy()
    tree=cKDTree(sph(positions,'ra','dec'))
    minsep=np.full(len(m),np.inf)
    for offset in TIMES:
        u=positions.copy()
        u['ra']+=offset*m.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(u.dec)))
        u['dec']+=offset*m.pmdec.fillna(0.)/3.6e6
        dist,index=tree.query(sph(u,'ra','dec'),k=2,workers=1)
        dist[index==np.arange(len(m))[:,None]]=np.inf
        minsep=np.minimum(minsep,np.rad2deg(2*np.arcsin(dist.min(axis=1)/2.))*3600.)
    checks['pair_arcsec']=minsep
    dup=np.zeros(len(m),bool)
    for key in ('tid','Gaia','tm_name'):
        dup|=((m[key]!='')&m[key].duplicated(False)).to_numpy()
    checks['pair_ID']=dup
    veto|=dup|(minsep<105.)
    path=pre/'data/index/targets.parquet'
    meta=pd.read_parquet(path,columns=['tic','ra','dec','n','secmin','secmax'])
    matches=meta.assign(tid=meta.tic.astype(str)).set_index('tid')
    checks['n_tess']=m.tid.map(matches.n).fillna(0).astype(int)
    ids={p.stem for folder in ['prep','lc','dv','tpf','focused','sparse']
             for p in (pre/'data'/folder).iterdir() if p.stem.isdigit()}
    y=meta[meta.tic.astype(str).isin(ids)].copy()
    record('TESS_prior',y,(None,'tic',None,'ra','dec'),300.,False,path)
    ext|=m.tid.isin(ids).to_numpy()
    details['guards']['TESS_prior']['id_sha256']=sha(('\n'.join(sorted(ids))+'\n').encode())
    checks['k2_excluded']=veto
    checks['external_overlap']=ext
    write('checks.csv',pd.DataFrame(checks))
    pin(DEST/'sources.json',(json.dumps(details,indent=2)+'\n').encode())
    print('Disjoint discovery / C16',sum(~veto),'also external',sum(~veto&~ext),flush=True)


if __name__=='__main__':
    prepare(Path(sys.argv[1]),Path(sys.argv[2]))
