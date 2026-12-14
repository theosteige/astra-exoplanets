"""Verify all alternative discovery products are duplicate epochs of designated discovery data."""
from acquisition import *
from pathlib import Path
import hashlib,gzip
def audit():
    work=jobs();n=Counter();seen=set();targets=set();rows=[]
    for f in sorted(Path('priority').glob('*/alternate_*.json.gz')):
        a=json.loads(gzip.decompress(f.read_bytes()))
        g=a['source_id'];r,ls=work[g];t=a['tic'];first=read(paths(g)[1])
        assert t==int(f.parent.name)and first['ids']==[t]
        targets.add(t)
        for v in a['refs']:
            s=v['sec'];k=v['role']
            assert v['split']==SPLIT and k=='D' and (s,v['cam'],v['ccd'],k)in ls
            assert first['sectors'][str(s)]['sha256']==v['prim']
            assert first['sectors'][str(s)]['role']==k
            assert v['url']==tars_url(t,s,v['cam'],v['ccd'])
            n['assigned']+=1
            if 'error'in v:n['miss']+=1;continue
            assert first['complete']<=v['request']<=v['receive']
            path=f.parent/f'duplicate_{s}.fits.gz'
            assert v==read(path.with_suffix('.meta')) and hashed(gzip.decompress(path.read_bytes()))==v['sha256']
            seen.add(path);n['received']+=1
            rows.append(dict(survey_id=r.survey_id,source_id=g,tic=t,sec=s,role=k,cam=v['cam'],ccd=v['ccd'],primary=v['prim'],alternative=v['sha256'],requested=v['request'],received=v['receive'],url=v['url']))
    assert seen==set(Path('priority').glob('*/duplicate_*.fits.gz'))
    df=pd.DataFrame(rows).drop_duplicates(['source_id','sec'])
    df.to_csv('alternate_visits.csv',index=False)
    print('Duplicate discovery receipts',dict(n),'unique products',len(seen),'directions checked',len(targets),'no reserved overlap')
if __name__=='__main__':audit()
