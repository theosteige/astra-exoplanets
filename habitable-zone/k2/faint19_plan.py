"""Name the additional masked records, preserving every prior censor and exclusion."""
from pathlib import Path
import sys,json,csv
import pandas as pd
from acquire import A,D,sha,product
from block19_catalog import DEST,BASE,PRE,read,emit,pin,parent
from faint19_guard import select,OUT as NEW
from faint19_schedule import roster,calc


def build():
    x=select()
    assert len(x)==441 and x.epic.nunique()==441
    assert set(x.test)=={'blocked'}and set(x.kind)=={'blocked'}
    assert not set(x.epic).intersection(read(DEST/'sample.csv').epic)
    assert all(x[k].is_unique for k in ('tid','epic','Gaia','tm_name'))
    assert set(x.epic)<=set(parent().epic)
    x['role']='censored_discovery';x['block']='reserved';x['external_use']='forbidden'
    calc(roster())
    assert list(x.epic)==list(read(NEW/'sample.csv').epic)
    print('Wrote',len(x),'SHA',sha((NEW/'sample.csv').read_bytes()),flush=True)
    return x


def records(x):
    lines=[]
    for v in x.itertuples():
        e=int(v.epic);campaign=int(v.train)
        p=A/'blocked'/f'{e}_c{campaign}.txt.json'
        q=json.loads(p.read_bytes())
        assert q['epic']==e and q['code']==campaign and q['lock']==PRE
        assert q['sha256']==v.sha256 and q['raw_sha256']==v.raw_sha256_if_different
        assert q['n_excluded']==v.rows_withheld and q['url'].endswith(product(e,campaign))
        assert p.with_suffix('.gz').is_file()
        assert q['n_excluded']>=500 and q['n_train']>=100
        lines.append(dict(epic=e,campaign=campaign,role='discovery',sha256=q['sha256'],raw=q['raw_sha256'],
                     first=q['first'],left=q['first']+28.,right=q['first']+47.,retained=q['n_train'],
                     excluded=q['n_excluded'],url=q['url'],initial_utc=q['utc']))
    controls=read(DEST/'receipts.csv')
    c=controls[controls.role=='masked_control']
    assert len(c)==12
    a=pd.DataFrame(lines);assert a.excluded.sum()==376367 and a.retained.sum()==1073575
    emit(NEW/'receipts.csv',pd.concat([a,c],ignore_index=True))
    print('Retained',a.retained.sum(),'excluded',a.excluded.sum(),flush=True)


if __name__=='__main__':
    x=build()
    if '--receipts'in sys.argv:records(x)
