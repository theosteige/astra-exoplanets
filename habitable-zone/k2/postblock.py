"""Discovery audit tables. This report consumes locked search outputs, never photometry."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from block19_catalog import OUT,DEST,read,emit,sha,pin
from block19_kernel import centers

SEAL='49e92e9be1a9303d37c5cfccda04cdb859507343fffd1d8184258a0aa5318cd1'


def verify():
    a=json.loads((OUT/'authorized.json').read_bytes())
    s=json.loads((OUT/'results.json').read_bytes())
    assert a['lock']==s['lock']==SEAL==sha((DEST/'lock.json').read_bytes())
    for f,h in s['products'].items():assert sha(Path(f).read_bytes())==h
    x=read(DEST/'sample.csv')
    inv=read(OUT/'inventory.csv')
    train=inv[inv.role=='discovery']
    assert len(train)==245 and set(train.epic)==set(x.epic)-{'212359362'}
    assert len(inv)==257 and inv.epic.is_unique
    assert train.retained.sum()==565953 and train.excluded.sum()==210169
    assert np.allclose(train.right-train.left,19.,atol=1.e-9)
    assert not ((train.L_archived_edge>=train.left)|(train.R_archived_edge<train.right)).any()
    assert (train.L_shutter_d.dropna()>=.25).all()and(train.R_shutter_d.dropna()>=.25).all()
    assert (train.analysis_gap_d.dropna()>=19.50).all()
    print('Numerical audit passed',len(train),flush=True)
    return x,train


def review():
    x,train=verify()
    controls=read(OUT/'known.csv')
    injection=read(OUT/'injection.csv')
    grid=read(OUT/'grid.csv.gz')
    s=grid[grid.role=='discovery']
    fold=read(OUT/'fold.csv.gz')
    f=fold[fold.role=='discovery'].copy()
    for field in ('preliminary','stable','shortlist'):
        f[field]=f[field].astype(str).str.lower().eq('true')
    keep=read(OUT/'shortlist.csv')
    assert len(keep)==f.shortlist.sum()
    ids=['epic','mode','sign','rank']
    assert not f.duplicated(ids).any()
    assert set(map(tuple,f.loc[f.shortlist,ids].values))==set(map(tuple,keep[ids].values))
    stages=[]
    for (mode,sign),v in f.groupby(['mode','sign']):
        for field in ('all','preliminary','stable','shortlist'):
            z=v if field=='all'else v[v[field]]
            stages.append(dict(mode=mode,sign=sign,stage=field,count=len(z),stars=z.epic.nunique(),
                               gap_stars=z.loc[z.n_forecast>0,'epic'].nunique()))
    out=pd.DataFrame(stages);emit(OUT/'progression.csv',out);print(out.to_string(index=False))
    geom=x[['epic','tid','Gaia','tm_name','mass','r','t','Tmag','n','sectors','prv','prg','pmg','pem','dur_h','depth1']].rename(columns={'n':'sectors_geo'})
    sel=keep.merge(geom,on='epic',validate='many_to_one').merge(train[['epic','left','right']],on='epic',validate='many_to_one')
    sel['optimistic']=sel.period.between(sel.prv,sel.pem)
    sel['conservative']=sel.period.between(sel.prg,sel.pmg)
    sel['nominal_size']=sel.raw_radius<=2.5
    sel['forecasts']=[' '.join(f'{c:.7f}'for c in centers(r.left+r.duration,r.right-r.duration,r.period,r.epoch))for r in sel.itertuples()]
    emit(OUT/'eligibility.csv',sel)
    print(sel[['epic','mode','sign','period','raw_z','raw_drop','raw_radius','optimistic','n_forecast']].round(3).head(24).to_string(index=False))
    b=controls.groupby(['sign',controls.n_area.ge(3)]).recovered.agg(['size','sum'])
    c=injection.groupby(['sign','radius']).agg(rows=('epic','size'),recovered=('recovered','sum'),preexisting=('prior_match','sum'))
    print('Known',b,sep='\n');print('Injection',c,sep='\n')
    rows=[]
    for key in ('L_shutter_d','R_shutter_d','analysis_gap_d','nearest_gap_d','L_trim','R_trim','retained','excluded'):
        q=train[key].dropna()
        rows.append(dict(quantity=key,n=len(q),minimum=q.min(),median=q.median(),maximum=q.max(),total=q.sum()))
    stats=pd.DataFrame(rows);emit(OUT/'gap_audit.csv',stats);print(stats.round(5).to_string(index=False))
    print(s[['phases','many_tested','pair_tested']].sum())
    print('searched',s.epic.nunique(),'incomplete',sum(~train.complete))


if __name__=='__main__':review()
