"""Alternative TARS reductions of the same already-seen TGLC discovery visits."""
from protocol import *
from acquisition import hashed,guard,session,parse_tars,tars_url
from pathlib import Path
import shutil
def test(idx,ii,work):
    g=list(work)[idx-1];r,ls=work[g]
    assert not Path(f'forecasts/{g}.json').exists()
    assert r.tars_ok and r.coordinated>1050 and r.ours>1050
    a=saved(g,'checks')['tests'][ii];assert a['sign']==1
    meta=read(paths(g)[1]);assert meta['split']==SPLIT and not meta['skip']
    tic=meta['ids'][0];b=Path(f'priority/{tic}');assert b.is_dir()
    shutil.copyfile('alternative.py',b/'alternative.py')
    refs=[];raw=[];allraw=[]
    print('TRY',idx,tic,a['period'],a['adjusted'],flush=True)
    with np.load(paths(g)[0])as original:
        for s,c,d,k in ls:
            if str(s)not in meta['sectors']:continue
            info=meta['sectors'][str(s)];assert info['role']==k
            if k=='T':
                q=build(g,original[str(s)],s,c,d)
                if q:allraw+=data_for([q])
                continue
            assert k=='D'and 1<=s<=55
            f=b/f'duplicate_{s}.fits.gz'
            u=tars_url(tic,s,c,d)
            row=dict(prim=info['sha256'],sec=s,role=k,url=u,split=SPLIT,cam=c,ccd=d)
            if f.exists():
                buf=gzip.decompress(f.read_bytes())
                row=read(f.with_suffix('.meta'));assert row['sha256']==hashed(buf)and row['url']==u
            else:
                try:
                    guard();row['request']=utc()
                    response=session().get(u,timeout=(9,40));response.raise_for_status()
                    buf=response.content;row['receive']=utc()
                    ar,h=parse_tars(buf,g,s,c,d,tic,r.ra,r.dec)
                    row.update(n=len(ar),sha256=hashed(buf),header=h)
                    f.write_bytes(gzip.compress(buf,compresslevel=4,mtime=0))
                    f.with_suffix('.meta').write_text(json.dumps(row,indent=1)+'\n')
                except Exception as e:
                    row.update(error=repr(e)[:250]);refs.append(row)
                    print('MISS',s,row['error'],flush=True);continue
            ar,h=parse_tars(buf,g,s,c,d,tic,r.ra,r.dec)
            q=build(g,ar,s,c,d)
            if q:
                raw+=data_for([q]);allraw+=data_for([q])
                print('GOT',idx,s,len(q.time),round(1e6*q.sig*sqrt(24*q.dt)),flush=True)
            refs.append(row)
    report=dict(tic=tic,source_id=g,which=ii,period=a['period'],refs=refs)
    for kind,arr in [('other',raw),('uniform',allraw)]:
        if not arr:continue
        v=fixed(arr,a['epoch'],a['period'],a['dur'],a['ing'],a['sign'],nphase=1024)
        print('REDUCTION',idx,kind,v.get('n'),v.get('nsec'),round(v.get('depth',0)*1e6),round(v.get('adjusted',0),2),{k:round(u,2)for k,u in v.get('sector',{}).items()},flush=True)
        report[kind]=v
    dump(report,b/f'alternate_{ii}.json.gz')
if __name__=='__main__':
    w=jobs()
    for name in sys.argv[1:]:test(*map(int,name.split('.')),w)
