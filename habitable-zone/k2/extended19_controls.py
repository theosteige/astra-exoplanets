"""Add already spent training controls, verify the late guard and record exposure IDs."""
from pathlib import Path
import csv,json,sys
import numpy as np
import pandas as pd
from acquire import A,D,sha,product
from acquire_ext import ext_sample,LOCKS
from extended19_guard import NEW,AGES,select,read,emit,pin,guard
from block19_plan import CONTROL
from block19_calibration import known

EXTRA={206215704:'blocked',206032309:'external',201238110:'external',249384674:'external',
       214787262:'external',212398486:'external',228758778:'external'}


def controls():
    raw=[];clocks=[]
    for stage in ('external','blocked'):
        history=read(D/stage/'history.csv')
        for ep in [e for e,k in EXTRA.items()if k==stage]:
            r=ext_sample(stage)[ep]
            assert r.kind==stage and r.known=='True' and len(r.train)==1
            q=history[(history.disposition=='CONFIRMED')&(history.default_flag==1)&
                    (history.epic==str(ep))&history.pl_orbper.notna()&history.pl_tranmid.notna()]
            assert len(q)>0 and q.pl_name.is_unique
            raw.append(dict(epic=ep,tid=r.tid,train=r.train[0],stage=stage,control=' + '.join(q.pl_name),
                   r=r.r,mass=r.mass,t=r.t,lum=r.lum,dur_h=r.dur_h,prv=r.prv,prg=r.prg,pmg=r.pmg,pem=r.pem))
            clocks.append(q)
    x=pd.DataFrame(raw);assert len(x)==7
    emit(NEW/'controls.csv',x)
    c=pd.concat([known(),*clocks],ignore_index=True)
    c=c['epic pl_name pl_orbper pl_tranmid pl_trandur default_flag'.split()]
    c['period_in_grid']=c.pl_orbper>=1.24
    assert len(c)==32 and c.pl_name.is_unique and set(c.epic.astype(int))==set(CONTROL)|set(EXTRA)
    emit(NEW/'clocks.csv',c)
    return x


def receipts(x):
    rows=[]
    for r in x.itertuples():
        e=r.epic;c=r.train
        old=read(D/r.stage/'inputs.csv')
        v=old.loc[old.epic==str(e)].iloc[0]
        p=A/r.stage/f'{e}_c{c}.txt.json'
        q=json.loads(p.read_bytes())
        assert q['epic']==e and q['code']==c and q['lock']==LOCKS[r.stage]
        assert q['sha256']==v.sha256 and q['url'].endswith(product(e,c))
        if r.stage=='blocked':
            assert q['raw_sha256']==v.raw_sha256_if_different and q['n_excluded']==v.rows_withheld>0
        else:
            assert q['n_excluded']==0 and q['raw_sha256']==q['sha256']
        assert p.with_suffix('.gz').is_file()
        rows.append(dict(epic=e,campaign=c,stage=r.stage,sha256=q['sha256'],raw=q['raw_sha256'],
                  first=q['first'],retained=q['n_train'],excluded=q['n_excluded'],url=q['url'],initial_utc=q['utc']))
    emit(NEW/'additional_receipts.csv',pd.DataFrame(rows))


def late(path):
    x=read(NEW/'sample.csv')
    y=pd.read_csv(path,dtype=str)
    assert len(y)==100
    sep,dup,bad=guard(x,y.copy(),(None,'TIC','GaiaDR3','ra','dec'),315.,AGES)
    assert not bad.any() and not dup.any()
    doc=dict(roster_sha256=sha(path.read_bytes()),count=len(y),minimum_arcsec=float(sep.min()),
             identity_matches=int(dup.sum()),limit=315.,label='Resolved prime-Kepler metadata only')
    pin(NEW/'late_coverage.json',(json.dumps(doc,indent=2)+'\n').encode())
    print(doc,flush=True)


def prior(file):
    from zipfile import ZipFile
    o=json.loads((NEW/'identifiers.json').read_bytes())['sources']
    assert not o['Exofinder']['hits']and not o['H24033274']['hits']
    entry=o['Skydex']
    from coherent_aliases import digest
    assert digest(file)==entry['sha256']
    review={}
    with ZipFile(file)as z:
        for hit in entry['hits']:
            if hit['field']=='prior_control':continue
            ep=hit['epic'];b=z.read(hit['member']);i=hit['byte']
            hdr=b.split(b'\n',1)[0].split(b',')
            col=b[b.rfind(b'\n',0,i)+1:i].count(b',')
            key=hdr[col].decode()
            assert hit['field']=='tid'
            assert (ep=='247218066'and key=='mag'and b[i-1:i]==b'.')or(ep=='205990913'and key=='expid')
            review[ep]=dict(tic=hit['term'],column=key,match='unrelated numeric field')
    assert len(review)==2
    pin(NEW/'id_review.json',(json.dumps(review,indent=2)+'\n').encode())


if __name__=='__main__':
    x=controls()
    if len(sys.argv)==3:
        receipts(x);late(Path(sys.argv[1]));prior(Path(sys.argv[2]))
