"""Check that all raw receipts fall inside explicit D or T visits. No flux access needed."""
from acquisition import *
def run():
    prepared=jobs()
    assert len(prepared)==6785
    nstart=0;N=Counter();miss=Counter();t1=None
    for g,(r,ls)in prepared.items():
        p,m=paths(g)
        if not m.exists():continue
        a=read(m)
        assert a['remote_commit']==REMOTE and a['split']==SPLIT
        assert a['started']>read_stamp
        if t1 is None or t1>a['started']:t1=a['started']
        for k,v in a['sectors'].items():
            assert (int(k),v['cam'],v['ccd'],v['role'])in ls
            assert v['requested']>=a['started']and v['received']>=v['requested']and v['received']<=a['complete']
            N[v['role']]+=1
        for err in a['issues']:assert err['sec']in [z[0]for z in ls]
        if a['skip']:miss[a['skip']]+=1
        N['stars']+=1;N['retrieved']+=len(a['sectors']);N['planned']+=a['planned']
    for f in sorted(Path('discovery_cuts').glob('*.json')):
        q=read(f);g=q['g'];r,ls=prepared[g]
        assert q['split']==SPLIT and(q['s'],q['camera'],q['ccd'],q['role'])in ls
        N['training_cutouts']+=1
    print('Checked',dict(N),'exclusions',dict(miss),'first retrieval',t1,'split',read_stamp,'audit time',utc())
if __name__=='__main__':
    read_stamp=read('split.json')['utc'];run()
