"""Independent directions in the same discovery exposures. No reserve accesses.
Use Earth barycentric differential light time to line up camera cadences to about a second.
"""
from diagnose import *
from geography import xyz,sha
from collections import defaultdict
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as unit
from astropy.utils import iers
iers.conf.auto_download=False
from functools import lru_cache
import warnings
def earth(btjd):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        q=get_body_barycentric('earth',Time(2457000+btjd,format='jd',scale='tdb'))
    return q.xyz.to_value(unit.au)*499.004783836/86400
def pool(work,limit):
    refs=defaultdict(list)
    for g,(r,ls)in list(work.items())[:limit]:
        p,m=paths(g)
        if not m.exists():continue
        a=read(m);assert a['split']==SPLIT
        if a['skip']:continue
        for s,c,h,k in ls:
            if str(s)in a['sectors']:
                z=a['sectors'][str(s)]
                assert z['role']==k
                refs[s,c].append((g,h,p,r.ra,r.dec,r.tmag))
    return refs
@lru_cache(maxsize=700)
def reference_curve(g,sec,path,cam,ccd):
    with np.load(path)as h:u=h[str(sec)]
    result=base(sec,u,cam,ccd)
    if not result:return
    curve,ok=result
    if mad(curve.y)>1.95*curve.sig:return
    return curve
def event_screen(row,sec,tc,sgn,d,ing,cam,ccd,ref,old):
    pos=xyz(row.ra,row.dec)[0]
    v=earth(tc)
    members=list(ref.get((sec,cam),[]))
    if sec<=55:
        bank=reference(sec,cam)
        if bank:
            for g,h in zip(bank[3].tolist(),bank[4].tolist()):
                oldr=old[g];members.append((g,h,F/f'train/{g}.npz',oldr.ra,oldr.dec,oldr.tmag))
    members=sorted(members,key=lambda x:(x[1]!=ccd,abs(x[5]-row.tmag),x[0]))
    result=[]
    for g,h,p,ra,dec,mag in members:
        if g==row.source_id:continue
        vec=xyz(ra,dec)[0]
        if np.linalg.norm(pos-vec)*206264.8<315:continue
        q=reference_curve(g,sec,p,cam,h)
        if not q:continue
        shift=v@(vec-pos)
        epoch=tc+shift
        if epoch<=q.time[0]or epoch>=q.time[-1]:continue
        raw=[(q.sec,q.time,q.y,q.dt,q.sig)]
        # Same signal shape, direction and detector time as the target event.
        sample=phases(packed(raw),np.array([epoch]),50.,d,ing,sgn)[0]
        if sample[1]<=0:continue
        result.append([g,h,float(sample[0]/sqrt(sample[1])),float(shift*86400)])
        if len(result)>=96:break
    def desc(a):
        if not len(a):return dict(n=0)
        z=np.array(a)
        return dict(n=len(a),median=float(np.median(z)),mad=float(mad(z)),positive=int(sum(z>0)),strong=int(sum(z>2)),opposing=int(sum(z< -2)),sumz=float(np.sum(np.clip(z,-4,4))/sqrt(len(a))))
    return dict(sec=sec,cam=cam,ccd=ccd,tc=tc,all=desc([x[2]for x in result]),same=desc([x[2]for x in result if x[1]==ccd]),control=result)
def test(idx,ii,work,ref,old,folder):
    g=list(work)[idx-1];r,ls=work[g]
    info=saved(g,'checks');v=info['tests'][ii];tic=info['metrics']['tic']
    m=read(paths(g)[1]);out=[]
    print('TRIAL',idx,ii,tic,round(v['period'],6),round(v['rp'],2),round(v['flux'],2),round(v['adjusted'],2),flush=True)
    bad=[]
    for s,k,tc,n,sig,a,b in v['events']:
        sec=int(s)
        entry=m['sectors'][str(sec)];cam=entry['cam'];ccd=entry['ccd']
        q=event_screen(r,sec,tc,v['sign'],v['dur'],v['ing'],cam,ccd,ref,old)
        q['target_z']=a/sqrt(b);q['target_depth']=a/b
        overlap=False
        for lbl in ['same','all']:
            test=q[lbl];count=test['n']
            if count>=7 and ((test['median']>=.65 and test['sumz']>3.35)or(test['strong']>=max(4,.25*count)and test['sumz']>3.3)):overlap=True
        if overlap:bad.append(int(k))
        q['shared']=overlap;out.append(q)
        def brief(z):return ' '.join(str(round(z.get(k,0),2))for k in ['n','median','sumz','strong','opposing'])
        print('event',sec,round(tc,6),round(a/sqrt(b),2),round(1.e6*a/b),'cam',brief(q['all']),'same',brief(q['same']),overlap,flush=True)
    arr=np.array(v['events']);keep=~np.isin(arr[:,1],bad)
    alt=total(arr[keep])
    print('UNSHARED',idx,ii,len(bad),'reduced',round(alt['z'],3),'left',alt['n'],flush=True)
    dump(dict(utc=utc(),g=g,tic=tic,trial=ii,period=v['period'],events=out,shared=bad,other=alt),folder/f'{g}_{ii}.json.gz')
def run(limit,args):
    limit=int(limit);folder=Path(f'detector_{limit}');folder.mkdir(exist_ok=True)
    work=jobs();ref=pool(work,limit)
    old={int(r.source_id):r for r in pd.read_csv(F/'cohort.csv',usecols=['source_id','ra','dec','tmag']).itertuples()}
    for x in args:
        idx,ii=map(int,x.split('.'))
        test(idx,ii,work,ref,old,folder)
if __name__=='__main__':run(sys.argv[1],sys.argv[2:])
