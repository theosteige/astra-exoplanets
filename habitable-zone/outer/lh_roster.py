"""Select an existing, audited archive subset from the CHEOPS discovery lock."""
from lh_public import *
from datetime import datetime as DT,timezone as Z
C=Path('cheops')
CH='6f4131026f176dc30b8304bb2de2d3b6522403b23856cef1cc371c3ec03305b4'
LEDGER='86b2616075756effa0070f2e71d2ab335e8eefc3b37cb0f21e1876f844b3c961'
def build():
    assert not (P/'lock.json').is_file()
    assert sha(C/'allocation.json')==CH and sha(C/'products.json.gz')==LEDGER
    prior=json.loads((C/'allocation.json').read_bytes())
    for n in ['visits.csv','hosts.csv','products.csv','tess.csv']:
        assert sha(C/n)==prior['files'][str(C/n)]
    lst=[u for u in read(C/'visits.csv')if u['tic']==TIC]
    v={r['file_key']:r for r in lst}
    tes={r['sector']:r for r in read(C/'tess.csv')if r['tic']==TIC}
    assert len(lst)==35 and len(v)==35 and sum(r['role']=='reserve'for r in lst)==8
    assert set(tes)=={'20','47','60'}and all(x['role']=='discovery'for x in tes.values())
    h=next(x for x in read(C/'hosts.csv')if x['tic']==TIC)
    write(P/'star.csv',[h]);write(P/'details.csv',lst);write(P/'tess.csv',list(tes.values()))
    out=[];used=set()
    for q in json.loads(gzip.decompress((C/'products.json.gz').read_bytes())):
        if str(q['tic'])!=TIC:continue
        kind=q['kind'];key=str(q['key']);supply=(kind,key)
        if kind=='2min':
            assert key in tes
            path=C/'raw/tess'/TIC/(key.zfill(3)+'.npz');url=q['url'];name=tes[key]['file']
        else:
            assert kind in ['default','rinf']and v[key]['role']=='discovery'
            path=C/'raw'/kind/TIC/(key+'.npz')
            url='https://dace.unige.ch/cheops/';name=next(x['product']for x in read(C/'products.csv')if x['tic']==TIC and x['file_key']==key and x['aperture']==kind)
        assert supply not in used and path.is_file() and path.with_suffix('.json').is_file()
        used.add(supply)
        out.append(dict(kind=kind,key=key,tic=TIC,role='discovery',file=str(path),extracted=q['extract'],archive=q['sha256'],n=q['n'],url=url,product=name,earlier_access=q['utc']))
    assert len(out)==57
    assert used=={(t,k)for t in ['default','rinf']for k,r in v.items()if r['role']=='discovery'}|{('2min',k)for k in tes}
    write(P/'inputs.csv',out)
    # Identify possible epoch sharing from file timestamps and published intervals.
    windows=[]
    for r in lst:windows.append(('CHEOPS',r['file_key'],r['role'],float(r['bjd_start']),float(r['bjd_end'])))
    for s,r in tes.items():
        b=DT.strptime(r['file'][4:17],'%Y%j%H%M%S').replace(tzinfo=Z.utc).timestamp()/86400.+2440587.5
        windows.append(('TESS',s,r['role'],b-1.,b+32.))
    a=read(P/'nasa.csv');projects=[]
    for host,key,role,start,end in windows:
        for r in a:
            planet=r['pl_name'][-1]
            per=float(r['pl_orbper']);e=float(r['pl_tranmid']);buf=float(r['pl_trandur'])/24.
            for n in range(math.ceil((start-e-buf)/per),1+math.floor((end-e+buf)/per)):
                when=e+n*per
                projects.append(dict(host=host,key=key,role=role,planet=planet,n=n,bjd=when,nominal_center=int(start<=when<=end)))
    overlap={(r['planet'],r['n'])for r in projects if r['role']=='discovery'}&{(r['planet'],r['n'])for r in projects if r['role']=='reserve'}
    for r in projects:r['shared']=int((r['planet'],r['n'])in overlap)
    write(P/'potential.csv',projects)
    write(P/'aliases.csv',[z for z in read(C/'published.csv')if z['tic']==TIC])
    print('projected',len(out),'candidate overlaps',sorted(overlap))
    print('e:',[(r['host'],r['role'],r['n'],r['shared'])for r in projects if r['planet']=='e'])
if __name__=='__main__':build()
