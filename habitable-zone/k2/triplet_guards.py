"""Identity, sky separations and receipt checks for the new K2-only cases."""
import re,json,sys
import numpy as np
import pandas as pd
from pathlib import Path
from acquire import sha, D,A
from nearby_catalog import guard,pin
from block19_catalog import read,emit
from triplet_astro import ROOT,PARENT,NAMES
AGES=(-17.5,-16.,0.,1.5,6.5,11.,13.)
META='9a9c1d8b19e43abbdfa1b161a6906a2d34b60cef8dcc2ebc6f49253a9ff4fd92'
SCOPE={'211332457':(5,18),'211966106':(16,18)}
def pack(v):return (json.dumps(v,indent=2,sort_keys=True)+'\n').encode()

def merged():
    g=read(ROOT/'static.csv')
    old=read(PARENT/'guarded.csv');prev=read(PARENT/'guard.csv')
    rules=json.loads((PARENT/'inputs.json').read_bytes())['guards']
    assert len(old)==len(prev)==181 and len(rules)==105
    assert tuple(g.epic)==NAMES
    idx=old.set_index('epic',drop=False).loc[list(NAMES)]
    assert (idx.Gaia.values==g.Gaia.values).all()
    assert g.nearIR.all() and (g.source_id.astype(str)==g.Gaia).all() and (g.ntic==1).all()
    assert not g.prior_tic.any() and g.prior.isna().all() and g.alternate_product.isna().all()
    z=prev.loc[old.epic.isin(NAMES)].reset_index(drop=True)
    assert not g.loc[g.epic.isin(SCOPE),'tm_name'].isna().any()
    assert g.exclusions.fillna('').tolist()==['survey|hybrid','superstamp','']
    rows=[]
    for k in rules:
        for i,r in enumerate(g.itertuples()):
            note='protected'
            if k=='FFIinitial':note='geometric roster superseded by FFIused'
            if k=='superstamp'and r.epic=='211966106':note='unaccessed metadata, M67 kept separately'
            if k in ('survey','hybrid') and r.epic=='211332457':note='TESS only, no K2 involvement'
            lo=max(315.,rules[k]['limit'])+r.pad
            v=z.iloc[i]
            rows.append(dict(epic=r.epic,key=k,limit=lo,sep=v[k+'_arcsec'],dup=v[k+'_duplicate'],
                   blocked=bool(v[k] or v[k+'_arcsec']<lo),classification=note))
    a=pd.DataFrame(rows)
    assert not (a.classification.eq('protected')&a.blocked).any()
    return g,a

def make(pre,root):
    g,a=merged();emit(ROOT/'prior.csv',a)
    g['ra']=g.ra2016;g['dec']=g.dec2016;g['pmra']=g.pmra3;g['pmdec']=g.pmdec3
    rows=[];meta={}
    def check(label,path,keys,limit=315.,moves=None,exception=None):
        x=pd.read_csv(path,dtype=str,keep_default_na=False)
        cols=keys.split();cols=[k.replace('TIC_ID','TIC ID')for k in cols];cols=[k if k!='-'else None for k in cols]
        t,u=cols[-2:]
        meta[label]=dict(n=len(x),sha256=sha(path.read_bytes()),columns=keys,limit=limit,motion=moves)
        if label=='FFIused':
            x=x.assign(tic=x.tic.str.split()).explode('tic').reset_index(drop=True)
        if label=='ps':x['gaia_dr3_id']=x.gaia_dr3_id.str.split().str[-1]
        x[t]=pd.to_numeric(x[t],errors='coerce');x[u]=pd.to_numeric(x[u],errors='coerce')
        if exception:
            allowed=x[x[cols[1]].eq(exception)]
            assert len(allowed)==1 and allowed.iloc[0][cols[2]]==g.loc[g.tid.eq(exception),'Gaia'].iloc[0]
            meta[label]['specific_identity_excluded']=exception
            x=x[x[cols[1]].ne(exception)].reset_index(drop=True)
        d0=np.full(len(g),np.inf);dup0=np.zeros(len(g),bool)
        if moves:
            ma,md,ep=moves
            pm=pd.to_numeric(x[ma],errors='coerce').fillna(0.)
            pn=pd.to_numeric(x[md],errors='coerce').fillna(0.)
        for yr in AGES if moves else (0.,):
            y=x.copy()
            if moves:
                y[t]+=pm*(2016.+yr-ep)/(3.6e6*np.cos(np.deg2rad(x[u])))
                y[u]+=pn*(2016.+yr-ep)/3.6e6
            d,du,_=guard(g,y,cols,limit,AGES)
            d0=np.minimum(d,d0);dup0|=du
        for j,r in enumerate(g.itertuples()):
            rows.append(dict(epic=r.epic,key=label,sep=d0[j],dup=dup0[j],limit=limit,
                blocked=bool(dup0[j]or d0[j]<limit),moving=moves is not None))
    moves=('pmra','pmdec',2016.)
    check('K2primary',D/'stellar.csv','epic ID GAIA ra dec',315.,('pmRA','pmDEC',2000.))
    check('K2latest',PARENT/'sample.csv','epic tid source_id ra16 dec16',315.,moves)
    check('outerK',root/'outer/kbridge/eligible.csv','epic tic gaia ra dec',400.)
    check('outerRV',root/'outer/yields/stars.csv','- tic source_id ra16 dec16',400.,moves)
    check('KICprior',root/'ttv/companion/potential.csv','- - - ra dec',400.)
    check('KICresolved',root/'ttv/companion/identity.csv','- TIC source_id ra16 dec16',400.,moves)
    check('FFIused',root/'ttv/ffi_footprint.csv','- tic source_id ra dec',315.,moves)
    assert meta['FFIused']['sha256']=='4958a039d6d58adc156fda71d7fb09f5e648d9881cfa18b68ec7e3c4b0304252'
    for k,path in [('survey','survey/stars.csv'),('hybrid','survey/hybrid/stars.csv.gz')]:
        check(k,root/path,'- tic source_id ra16 dec16',315.,moves,'468984016')
    check('ps',pre/'results/ps_compact.csv','- tic gaia_dr3_id ra dec')
    check('toi',pre/'ref/nasa_toi.dat','- tid - ra dec')
    check('ctoi',pre/'ref/exo_ctoi.dat','- TIC_ID - RA Dec')
    out=pd.DataFrame(rows);print(out.pivot(index='key',columns='epic',values='sep').round(2))
    assert not out.blocked.any(),out[out.blocked]
    emit(ROOT/'fresh.csv',out)
    files=[D/'inputs.csv',D/'blocked/inputs.csv',D/'external/inputs.csv',D/'latek/inputs.csv',D/'pdc_inputs.csv',
            *[D/f/'receipts.csv'for f in ('nearby','optics','precision','everest','everest2')],
            *sorted(D.glob('*/sample.csv')),D/'sample.csv',D/'optics/analog.csv',Path('findings/isolated/212621588/test_design/analog.csv'),
            *[root/'outer/kbridge'/(f+'.csv')for f in ('k2','cheops','tess','inputs')]]
    stamped={}
    for file in files:
        df=pd.read_csv(file,dtype=str)
        ids=set(str(v)for k in ('epic','EPIC','star') if k in df for v in df[k])
        tids=set(str(v)for k in ('tic','tid','TIC') if k in df for v in df[k])
        if 'triplet'in str(file):continue
        assert not set(NAMES)&ids and not set(g.tid)&tids, file
        stamped[str(file.relative_to(root))if file.is_relative_to(root)else str(file)]=dict(n=len(df),sha256=sha(file.read_bytes()))
    pattern=re.compile(r'(?<!\d)('+'|'.join(list(NAMES)+list(g.tid))+r')(?!\d)')
    bad=[str(p)for p in A.rglob('*')if pattern.search(str(p))]
    assert bad==[],bad
    meta['pre_open_receipts']=stamped
    meta['pre_open_archive_name_matches']=bad
    meta['ages_since_2016']=AGES
    meta['purpose']='K2-only. Superstamp is preparatory catalog metadata. TESS remains forbidden including TIC 468984016 S45 short cadence and S34 FFI.'
    pin(ROOT/'audit.json',pack(meta))
    b=Path('tmp/triplet/guard.csv').read_bytes()
    assert sha(b)==META;pin(ROOT/'guard.csv',b)

def verify():
    g,a=merged()
    assert (ROOT/'prior.csv').read_bytes()==a.to_csv(index=False,float_format='%.14g',lineterminator='\n').encode()
    b=read(ROOT/'fresh.csv')
    assert not b.blocked.any() and not b.dup.any() and (b.sep>=b.limit).all()
    assert set(b.epic)==set(NAMES)and not b.duplicated(['epic','key']).any()
    assert sha((ROOT/'guard.csv').read_bytes())==META
    assert json.loads((ROOT/'audit.json').read_bytes())['pre_open_archive_name_matches']==[]
    return g
if __name__=='__main__':
    if len(sys.argv)==3:make(Path(sys.argv[1]),Path(sys.argv[2]))
    print(verify()[['epic','tid','train','test']])
