"""C5 and C18 pointing search. Check previous receipts and disjoint C16 coverage."""
from pathlib import Path
import sys,json,csv
import numpy as np
import pandas as pd
from acquire import A,D,sha
from block19_catalog import read,emit,pin
from nearby_catalog import guard
from reseed_catalog import checks,AGES
from singlefold_catalog import table,KEYS
from extended19_guard import add

PLAN=D/'drift'
OUT=Path('findings/drift')
TMP=Path('tmp/drift')


def generate(pre,root):
    x,z,c16,m=checks(pre,root)
    print('Earlier campaign census',len(x),len(c16),flush=True)
    ds=root/'astra-exoplanets/habitable-zone'
    masks=m['guards']
    def addmask(label,src,keys=KEYS,lim=315.,epoch=False,exclude=False):
        cat=table(src)
        if label=='frontier':cat=cat[cat.tier!='check']
        if exclude:cat=cat[~cat.epic.isin(x.epic)]
        if label=='FFIused':
            cat=cat.assign(tic=cat.tic.str.split()).explode('tic').reset_index(drop=True)
        n=len(cat)
        if epoch:
            cols=keys[-2:]
            for col in ('pmra','pmdec',*cols):cat[col]=pd.to_numeric(cat[col],errors='coerce')
            pieces=[]
            for offset in (-16.,0.,1.5,6.5,11.,13.):
                w=cat.copy()
                w[cols[0]]=cat[cols[0]]+offset*cat.pmra.fillna(0.)/3.6e6/np.cos(np.deg2rad(cat[cols[1]]))
                w[cols[1]]=cat[cols[1]]+offset*cat.pmdec.fillna(0.)/3.6e6
                pieces.append(w)
            cat=pd.concat(pieces,ignore_index=True)
        sep,dup,bad=guard(x,cat,keys,lim,AGES)
        z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
        masks[label]=dict(limit=lim,n=n,sha256=sha(src.read_bytes()),blocked=int(sum(bad)),moving=epoch)
    for label in ('block19','extended19','unused19','faint19','imaged','precision'):
        addmask(label,D/label/'sample.csv')
    for label,src in [('revisit',ds/'revisit/allocation.csv.gz'),('NIRPS',root/'outer/nirps/scope.csv'),
           ('UVES',root/'outer/uves/identities.csv'),('HIRES',root/'outer/hires25/priority.csv'),
           ('gaiaultra',root/'outer/gaiaultra/directions.csv.gz'),('TRAPPIST_S',root/'outer/trappists/stars.csv')]:
        add(x,z,m,label,src,True,315. if label=='revisit'else 400.)
    addmask('frontier',ds/'frontier/stars.csv.gz',(None,'tic','source_id','ra','dec'),epoch=True)
    addmask('FFIused',root/'ttv/ffi_footprint.csv',(None,'tic','source_id','ra','dec'),epoch=True)
    addmask('TT_gap',root/'ttv/gap/roster.csv',(None,'TIC','GaiaDR3','ra','dec'))
    addmask('prior_mixed',root/'outer/kbridge/stars.csv',('epic','tic','gaia','ra','dec'))
    addmask('resolved',root/'ttv/resolved/metadata.csv',(None,'TIC','GaiaDR3','ra','dec'))
    addmask('known_timers',ds/'temper/roster.csv.gz',(None,None,None,'ra','dec'))
    addmask('m67',D/'superstamp/clusters.csv')
    # Every peer in the original coherent cohort is covered in the pair check.
    # Previously reviewed aliases are retained as provenance, never relabeled as tests.
    k2={'C16','peers','prior','controls850','controls588','tail19','return19','m67','precision','prior_mixed',
        'block19','extended19','unused19','faint19','imaged','outerK2'}
    k2.update(k for k in masks if k.startswith('K2'))
    for scope,guard_names in [('campaigns',sorted(k2)),('all_guards',sorted(k for k in masks if k!='FFIinitial'))]:
        def reasons(row):
            pad=row['pad']
            return '|'.join(k for k in guard_names if row[k]or row[k+'_duplicate']or
                              row[k+'_arcsec']<max(315.,masks[k]['limit'])+pad)
        data=z.assign(pad=x['pad']).to_dict('records')
        x[scope]=[reasons(row)for row in data]
        x[scope+'_sep']=z[[k+'_arcsec'for k in guard_names]].min(axis=1)
    x['C16_sep']=z.C16_arcsec
    x['previously_released']=x.epic.isin(c16.epic)
    x['in_primary']=x.epic.isin(read(D/'coherent/potential.csv').epic)
    x['earlier']=x.epic.isin(read(D/'reseed/sample.csv').epic)
    x['preselect']=x.in_primary&x.campaigns.eq('')&~x.previously_released&~x.alias_risk
    x['external_quiet']=x.all_guards.eq('')
    print('Audit',x.groupby(['in_primary','preselect','external_quiet']).size())
    print('C16 proximity percentiles',np.quantile(x.loc[x.in_primary,'C16_sep'],[0,.1,.5,.8,1]))
    print('Public claims',x[x.preselect].prior.value_counts().head(9))
    print('Known',x[x.preselect].known.value_counts())
    print('Static',x[x.preselect]['flags'].value_counts(dropna=False).head(10))
    print('Gates',sorted(k2))
    print('Identifiers',x[x.preselect&x.known.fillna(False)].epic.tolist())
    print('Missing',x[x.preselect].prg.isna().sum())
    m['k2_guards']=sorted(k2);m['external_rules']='External time series will remain forbidden for every target, including stars with no overlap.'
    TMP.mkdir(exist_ok=True)
    for label,v in [('candidates',x),('masks',z),('c16',c16)]:
        v.to_csv(TMP/(label+'.csv'),index=False,float_format='%.14g')
    (TMP/'guard.json').write_text(json.dumps(m,indent=2)+'\n')


if __name__=='__main__':generate(Path(sys.argv[1]),Path(sys.argv[2]))
