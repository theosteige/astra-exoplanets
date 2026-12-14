"""Pre-opening receipt and sky audit. No signal values, timestamps, image data or FITS headers."""
from pathlib import Path
import json,re,sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from left19_astro import RUN,candidates,VETO
from block19_catalog import IDS,read,emit,pin
from triplet_guards import AGES,pack
from acquire import D,A,sha
from latek_candidates import sph

def move(x,epoch,has_motion):
    ra=x.ra.to_numpy(float)
    de=x.dec.to_numpy(float)
    if not has_motion:return sph(x,'ra','dec')
    px=x.pmra.fillna(0.).to_numpy(float)/(3.6e6*np.cos(np.deg2rad(de)))
    py=x.pmdec.fillna(0.).to_numpy(float)/3.6e6
    return np.stack([sph(pd.DataFrame(dict(ra=ra+px*(dt+2016-epoch),dec=de+py*(dt+2016-epoch))),'ra','dec')for dt in AGES],axis=1)

def legacy():
    base=read(RUN/'guarded.csv')
    audit=read(RUN/'guard.csv')
    guard=json.loads((RUN/'inputs.json').read_bytes())['guards']
    assert len(base)==len(audit)==181 and len(guard)==115
    indices=base.reset_index().set_index('epic')['index']
    rows=[]
    for c in candidates().itertuples():
        v=audit.iloc[indices[c.epic]]
        for k,l in guard.items():
            kind='protect'
            if k in ('FFIinitial','peers'):kind='replaced_by_footprint_or_thinning'
            if k in ('survey','hybrid','earlier','past_nearby','past_other_near','TESSprior') and c.TESS_ID:
                kind='no_tess'
            if k=='extra_inventory'and c.epic=='204489514':kind='static_host_self'
            lo=max(315.,l['limit'])
            rows.append(dict(epic=c.epic,key=k,policy=kind,sep=v[k+'_arcsec'],limit=lo,dup=v[k+'_duplicate'],
                            conflict=bool(v[k] or v[k+'_arcsec']<lo or v[k+'_duplicate'])))
    return pd.DataFrame(rows)

def sources(root):
    rows=[D/'inputs.csv',D/'blocked/inputs.csv',D/'external/inputs.csv',D/'latek/inputs.csv',D/'pdc_inputs.csv',
        *[D/f/'receipts.csv'for f in ('nearby','optics','precision','everest','everest2')],
        *sorted(D.glob('*/sample.csv')),D/'sample.csv',D/'optics/analog.csv',D/'fill_track/positive.csv',
        Path('findings/isolated/212621588/test_design/analog.csv'),D/'triplet/guard.csv',D/'serendip/guards64.csv',
        *[root/'outer/kbridge'/(f+'.csv')for f in ('k2','cheops','tess','inputs','eligible')]]
    for p in rows:
        if p.parent!=RUN:yield p

def closest(g,y,epoch,has):
    tree=cKDTree(move(y,epoch,has).reshape((-1,3)))
    d,_=tree.query(move(g,2016.,True).reshape((-1,3)),workers=1)
    return np.rad2deg(2*np.arcsin(np.minimum(1.,d/2.))).reshape((len(g),len(AGES))).min(axis=1)*3600.

def table(g,root):
    rows=[];metadata={}
    names=set(g.epic);tids=set(g.tid)
    gaia=set(g.Gaia)|set(g.dr3_reference.dropna())
    if (RUN/'static.csv').exists():gaia |= set(read(RUN/'static.csv').source_id)
    for p in sources(root):
        tag=str(p.relative_to(root))if p.is_relative_to(root)else str(p)
        df=pd.read_csv(p,dtype=str,keep_default_na=False)
        def hits(k,ids):return sorted({v for s in k if s in df for v in set(df[s])&ids})
        dup=hits(['epic','EPIC','star'],names)+hits(['tic','tid','TIC'],tids)+hits(['source_id','gaia','Gaia','GAIA','tic_gaia'],gaia)
        m=metadata[tag]=dict(n=len(df),sha256=sha(p.read_bytes()),direct=dup)
        assert not dup,(tag,dup)
        u,v=('ra16','dec16')if 'ra16'in df else('ra','dec')
        if u not in df or v not in df:continue
        mv=all(q in df for q in ('pmra','pmdec'))
        use=[u,v]+(['pmra','pmdec']if mv else [])
        f=df[use].rename(columns={u:'ra',v:'dec'}).apply(pd.to_numeric,errors='coerce')
        f=f.dropna(subset=['ra','dec'])
        if f.empty:continue
        # If the reference epoch is not explicit, bracket both common conventions.
        epochs=[2016.] if u=='ra16'or not mv else [2000.,2016.]
        d=np.minimum.reduce([closest(g,f,t,mv)for t in epochs])
        cut=400. if tag.startswith('outer')else 315.
        m.update(epochs=epochs,propagated=mv,used=len(f),columns=use,limit=cut,minimum_arcsec=float(d.min()))
        for e,t in zip(g.epic,d):rows.append(dict(epic=e,roster=tag,sep=t,limit=cut,blocked=(t<cut)))
    ptn=re.compile(r'(?<!\d)('+'|'.join(sorted(names|tids|gaia))+r')(?!\d)')
    found=[str(p)for p in A.rglob('*')if ptn.search(str(p))]
    xyz=move(g,2016.,True)
    for i,e in enumerate(g.epic):
        t=np.delete(xyz,i,0).reshape((-1,3))
        d0=np.linalg.norm(xyz[i,:,None,:]-t[None,:,:],axis=2).min()
        d=np.rad2deg(2.*np.arcsin(min(1.,d0/2.)))*3600.
        rows.append(dict(epic=e,roster='other 37 proposed',sep=d,limit=315.,blocked=d<315.))
    return pd.DataFrame(rows),dict(sources=metadata,pre_open_archive_names=found,year_offsets=AGES,
        purpose='Additional K2-only identity and motion audit. No files with measurements opened. All TESS visits remain excluded.')

def check():
    l=legacy()
    assert not l.loc[l.policy.eq('protect'),'conflict'].any()
    a=json.loads((RUN/'audit.json').read_bytes());v=read(RUN/'cross.csv')
    assert a['pre_open_archive_names']==[]and all(not z['direct']for z in a['sources'].values())
    assert (v.sep>=v.limit).all() and not v.blocked.any() and v.epic.nunique()==38
    assert (RUN/'legacy.csv.gz').exists()
    assert set(v.epic)==set(candidates().epic)
    print('Double-epoch sky minimum',v.sep.min(),'K2',v[v.roster.ne('other 37 proposed')].sep.min(),len(a['sources']),'ledgers')
    return v

def make(root,save=False):
    g=candidates()
    if (RUN/'static.csv').exists():
        q=read(RUN/'static.csv')
        assert (q.epic.to_numpy()==g.loc[g.epic.ne(VETO),'epic'].to_numpy()).all()
        for name,col in zip(('ra','dec','pmra','pmdec'),('ra2016','dec2016','pmra3','pmdec3')):
            g[name]=g.epic.map(q.set_index('epic')[col]).fillna(g[name])
    l=legacy()
    print('Conflicts by policy',l[l.conflict].policy.value_counts().to_dict())
    assert not l.loc[l.policy.eq('protect'),'conflict'].any(),l[l.policy.eq('protect')&l.conflict]
    r,m=table(g,root)
    print('Identifier-only plus sky catalogs',len(m['sources']),len(r),'archive names',len(m['pre_open_archive_names']))
    print(r.groupby('roster').sep.min().sort_values().head(8))
    assert not r.blocked.any(),r[r.blocked]
    if save:
        assert (RUN/'static.csv').exists()
        emit(RUN/'legacy.csv.gz',l);emit(RUN/'cross.csv',r);pin(RUN/'audit.json',pack(m));check()

if __name__=='__main__':
    if '--check' in sys.argv:check()
    else:make(Path('..'),'--save'in sys.argv)

def latest(root=Path('..')):
    path=root/'outer/neid4/stars.csv'
    g=candidates()
    s=read(RUN/'static.csv')
    y=pd.read_csv(path,dtype=IDS|{'tic':str})
    assert set(y.tic).isdisjoint(g.tid)
    assert set(y.source_id).isdisjoint(set(g.Gaia)|set(s.source_id))
    v=y[['ra16','dec16','pmra','pmdec']].rename(columns=dict(ra16='ra',dec16='dec'))
    d=closest(g,v,2016.,True)
    assert np.min(d)>=400.
    info=dict(file='outer/neid4/stars.csv',sha256=sha(path.read_bytes()),rows=len(y),direct=0,minimum=float(np.min(d)),
        epochs=AGES,prior='left19 motion directions all 38')
    pin(RUN/'neid4.json',pack(info))
    return info
