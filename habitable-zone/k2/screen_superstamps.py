"""Replace geometric PSF candidates with verified campaign-specific filenames."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
from nearby_catalog import pin,guard,prior_hits
from precision_catalog import TIMES
from audit_superstamps import OUT,cat,match
from singlefold_catalog import table
from acquire import sha
from burst import send,COLUMNS,URL


def filenames():
    x=pd.read_csv(OUT/'clusters.csv',dtype={k:str for k in ('epic','tid','Gaia')})
    x=x[(~x.ambiguous)&(~x.any_guard)&(x.c16|x.c18)].copy()
    selected=[]
    for fld,z in x.groupby('field'):
        a=z.reset_index(drop=True)
        f=pd.read_csv(cat('manifest_'+fld),sep=' ',names='ra dec channel psf_id J H K'.split())
        pos=a[['ra','dec']].copy()
        pos['ra']-=16.*a.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(a.dec)))
        pos['dec']-=16.*a.pmdec.fillna(0.)/3.6e6
        d,i=match(pos,f);d2,i2=match(a,f)
        near=np.minimum(d,d2)
        v=f.iloc[np.where(d<=d2,i,i2)].reset_index(drop=True)
        a['psf_sep']=near
        a['psf_file']=(near<=1.65)&~((d<=1.65)&(d2<=1.65)&(i!=i2))
        for k in ('channel','psf_id','J','H','K'):
            a[k]=np.where(a.psf_file,v[k],np.nan)
        a['eligible_file']=a.c5|a.psf_file
        selected.append(a)
        print(fld,'prelim',sum(a.repeat),'actual',sum(a.eligible_file),'PSF',sum(a.psf_file),
            'SFF',sum(a.c5),'brighter',sum(a.eligible_file&a.bright_dwarf))
    return pd.concat(selected,ignore_index=True)


def extra(pre,root,x):
    import pyarrow as pa
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    veto=np.zeros(len(x),bool);info={}
    def compare(label,path,y,cols):
        d,dup,bad=guard(x,y,cols,300.,TIMES)
        x[label+'_arcsec']=d;x[label+'_ID']=dup;veto[:]|=bad
        info[label]=dict(n=len(y),sha256=sha(path.read_bytes()))
    for label,path in [('north','north/tables.csv'),('more','extension/deeper/stars.csv'),
                        ('giant','giant/stars.csv'),('mt','mt/stars.csv')]:
        file=root/'outer'/path
        cols=(None,'tic',None,'ra','dec')
        compare(label,file,table(file,cols),cols)
    q=root/'outer/quiet';ids=table(q/'tables.csv');hosts=table(q/'hosts.csv')
    z=hosts[hosts.host.isin(ids.host)].copy()
    z['tic']=z.tic.str.replace('TIC ','',regex=False);z['gaia']=z.gaia.str.split().str[-1]
    compare('quiet',q/'tables.csv',z,(None,'tic','gaia','ra','dec'))
    f=pre/'data/index/targets.parquet'
    y=pd.read_parquet(f,columns=['tic','ra','dec'])
    ids={p.stem for group in ('prep','lc','dv','tpf','focused','sparse')
         for p in (pre/'data'/group).iterdir()if p.stem.isdigit()}
    compare('TESSprior',f,y[y.tic.astype(str).isin(ids)].copy(),(None,'tic',None,'ra','dec'))
    x['public_index'],_ = prior_hits(x,pre/'ref',root/'refs')
    x['extra']=veto|x.tid.isin(ids)|(x.public_index!='')
    pin(OUT/'extra.json',(json.dumps(info,indent=2)+'\n').encode())
    pin(OUT/'verified.csv',x.to_csv(index=False,float_format='%.12g',lineterminator='\n').encode())
    return x[x.eligible_file&~x.extra].copy()


def tics(m):
    out=OUT/'tic.csv'
    if out.is_file():return
    ids=sorted(set(m.tid))
    receipts=[];rows=[]
    for i in range(0,len(ids),500):
        v=ids[i:i+500]
        b=send([int(z)for z in v]);q=json.loads(b)
        assert q['status']=='COMPLETE'
        receipts.append(dict(url=URL[:-1],columns=COLUMNS,service='Mast.Catalogs.Filtered.Tic.Rows',sha256=sha(b),targets=v,n=len(v),returned=len(q['data'])))
        for a in q['data']:
            assert str(a['ID'])in v
            rows.append({k:a.get(k)for k in COLUMNS.split(',')})
    print('TIC',len(ids),len(rows))
    import csv,io
    h=io.StringIO();writer=csv.DictWriter(h,COLUMNS.split(','),lineterminator='\n');writer.writeheader();writer.writerows(rows)
    pin(out,h.getvalue().encode())
    pin(OUT/'tic_sources.json',(json.dumps(receipts,indent=2)+'\n').encode())


if __name__=='__main__':
    m=extra(Path(sys.argv[1]),Path(sys.argv[2]),filenames())
    print(m.groupby(['field','bright_dwarf','c5','psf_file','c16','c18']).size(),flush=True)
    tics(m)
