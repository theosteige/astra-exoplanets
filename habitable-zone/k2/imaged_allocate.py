"""Build a finite exact set of permitted discovery exposures and disjoint reserves."""
import csv,sys,json,gzip,re
from pathlib import Path
import numpy as np
import pandas as pd
from imaged_power import DEST,eligible
from block19_catalog import read,emit,sha,pin
from acquire import A,D,product
from acquire_ext import extension_product

KNOWN={150428135:29,420112589:31,271971130:34,44898913:5,198485881:9}


def pack(path,meta):pin(path,(json.dumps(meta,indent=2,ensure_ascii=False)+'\n').encode())


def cases():
    q=eligible()
    b=read(DEST/'best.csv')
    b=b[(b.joint_small>=.024)|(b.joint_rocky>=.0015)|(b.epic=='246331418')].copy()
    assert len(b)==12 and b.epic.is_unique
    b['role']=np.select([b.epic.eq('246331418'),b.joint_small>=.20,b.joint_small>=.05],
                        ['low_power_multiple','primary','secondary'],default='low_power')
    x=b.merge(q[['epic','tm_name','ra16','dec16','tm','roster','mkr','dsize','mass','lum','t','pem','mag',
         'blend','plx','pm_sep','ao','inner','smallest','released_files','geom','short','n_short','n_geom']],
              on=['epic','tm'],validate='one_to_one')
    assert len(x)==12 and set(x.roster)=={'primary','external'}
    assert x.nearest.min()>400. and (x.dsize<.02).all()
    src=read(DEST/'receipts.csv.gz')
    records=[]
    for s in x.itertuples():
        train=set(map(int,s.main.split()));reserve=set(map(int,s.reserve.split()))
        assert train and reserve and not train&reserve
        assert train|reserve==set(map(int,s.short.split()))
        raw=src[src.epic==s.epic]
        assert len(raw)==len(train)+len(reserve)
        for r in raw.itertuples():
            assert re.fullmatch(r'tess\d{13}-s%04d-%016d-\d{4}-s_lc.fits'%(r.sector,int(s.tid)),r.file)
            records.append(dict(epic=s.epic,tid=s.tid,sector=r.sector,file=r.file,
                       mode='discovery'if r.sector in train else 'withheld'))
    assert sum(r['mode']=='discovery' for r in records)==21
    return x,pd.DataFrame(records)


def archive(x):
    pairs=[]
    for tag,folder in [('primary',D),('external',D/'external')]:
        raw=read(folder/'inputs.csv')
        for s in x[x.roster==tag].itertuples():
            k=int(s.train)
            rt,=raw[(raw.epic==s.epic)&(raw.code==k)].to_dict('records')
            assert int(rt['rows_withheld'])==0 and len(rt['sha256'])==64
            rel=(product if tag=='primary'else extension_product)(int(s.epic),k)
            pairs.append(dict(epic=s.epic,tid=s.tid,mode='previous_discovery',campaign=k,
                    stream='train'if tag=='primary'else tag,
                    url='https://archive.stsci.edu/hlsps/'+rel,sha256=rt['sha256']))
            if tag=='primary':
                assert k==5 and s.test=='18'
                pairs.append(dict(epic=s.epic,tid=s.tid,mode='withheld',campaign=18,stream='forbidden'))
    return pd.DataFrame(pairs)


def control_data(pre,root):
    src=root/'survey/stars.csv'
    star=pd.read_csv(src)
    x=star[star.tic.isin(KNOWN)].copy().sort_values('tic')
    assert len(x)==5 and x.group.eq('control').all()
    data=pre/'results/ps_compact.csv'
    y=pd.read_csv(data)
    y=y[y.tic.isin(KNOWN)&(y.tran_flag==1)].copy()
    assert len(y)==9 and y.pl_name.is_unique
    keys=['tic','pl_name','pl_orbper','pl_tranmid','pl_trandur','pl_trandep','pl_rade']
    planets=y[keys].sort_values(['tic','pl_orbper'])
    records=root/'survey/receipts/discovery_01.jsonl.gz'
    with gzip.open(records,'rb')as f:
        m=[json.loads(line)for line in f if any(('"tic":'+str(t)+',').encode()in line[:80]for t in KNOWN)]
    assert len(m)==5
    info={};rows=[]
    for obj in m:
        tic=obj['tic']
        s,=x[x.tic==tic].to_dict('records')
        forbidden=set(map(int,s['reserve'].split()))
        allowed=set(map(int,s['sectors'].split()))-forbidden
        assert len(allowed)==len(obj['m'])==KNOWN[tic]
        assert set(v['SECTOR'] for v in obj['m'])==allowed
        assert (root/'cache'/f'{tic}.npz').stat().st_size==obj['n'] and len(obj['h'])==64
        info[str(tic)]=dict(sectors=sorted(allowed),exclude=sorted(forbidden),npz_bytes=obj['n'],npz_sha256=obj['h'],discovery_bins=sum(v['nbin']for v in obj['m']))
        for v in obj['m']:
            assert v['TICID']==tic and len(v['sha256'])==64
            rows.append(dict(tid=tic,sector=v['SECTOR'],sha256=v['sha256'],url=v['url'],file=v['filename'],
                        bins=v['nbin'],origin=v['origin']))
    refs=dict(survey=sha(src.read_bytes()),receipts=sha(records.read_bytes()),planet_catalog=sha(data.read_bytes()),
         authority='Previously used parent two-minute discovery sectors only. Use existing eight-minute discovery bins. Never retrieve any other sector for these controls.',
         known=info)
    return refs,planets,pd.DataFrame(rows).sort_values(['tid','sector'])


def ledger():
    x,t=cases();k=archive(x)
    emit(DEST/'sample.csv',x)
    emit(DEST/'sectors.csv',t)
    emit(DEST/'campaigns.csv',k)
    print('TESS',t['mode'].value_counts().to_dict(),'K2',k['mode'].value_counts().to_dict(),flush=True)
    print(x[['epic','tid','main','reserve','train','test','role']].to_string(index=False))


if __name__=='__main__':
    ledger()
    if len(sys.argv)>1:
        refs,planets,controls=control_data(Path(sys.argv[1]),Path(sys.argv[2]))
        assert len(controls)==108
        pack(DEST/'controls.json',refs)
        emit(DEST/'controls.csv',planets)
        emit(DEST/'control_exposures.csv',controls)
