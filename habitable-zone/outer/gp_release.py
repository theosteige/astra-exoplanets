"""GP frozen local projections. No reader for HARPS-N or any locked velocity."""
from gp_calendar import *
from jr_release import once
from pathlib import Path
import pyarrow as pa
ALLOC=G/'allocation.json';OBS=G/'discovery';RESULT=G/'results'
CONTROL=Path('ohp/results/nightly.csv.gz')
LONG={'H':-70.73,'Q':-70.73,'J':-155.48,'K':-155.48,'V':-2.55,'HN':-17.88}
SCIENCE={'Bank':'DRVmlcnzp e_DRVmlcnzp RVdrsnzp e_RVdrsnzp DRVmlc e_DRVmlc CRX dLW Halpha NaD1 NaD2 Flag FWHMDRS Contrast BIS SNRDRS BERV NZPmlc NZPdrs ExpTime RHKp e_RHKp',
'CLS':'RVel e_RVel SVal cts',
'VIS':'a_rv err_a_rv rv err_rv dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift spec_flag'}
def night(t,k):
    return np.floor(np.asarray(t)+LONG[k]/360.).astype(int)
def canon(t):
    return [{k:str(v)for k,v in r.items()}for r in t]
def receipt():
    rows=tables()
    if any(canon(v)!=read(CAL/k)for k,v in rows.items()):raise ValueError('calendar drift')
    g=rows['records.csv.gz'];d,r,p=([x for x in g if x['role']==role]for role in 'DRP')
    if list(map(len,(d,r,p)))!=[195,45,1119]:raise ValueError('selection')
    if not all(x['arm']=='HN'for x in r)or {x['src']for x in d}!=set(SCIENCE):raise ValueError('sources')
    if min(abs(x['jd']-y['jd'])for x in d for y in r+p)<=1.02:raise ValueError('protected')
    bins=[]
    for k in LONG:
        v=sorted((x['jd'],x['night'])for x in d+r if x['arm']==k)
        t,q=map(np.array,zip(*v));n=night(t,k)
        if not np.array_equal(np.diff(n)!=0,np.diff(q)!=0):raise ValueError('night identity')
        gap=np.min(abs((t+LONG[k]/360.+.5)%1.-.5))
        if gap<.22:raise ValueError('near noon')
        bins.append(dict(arm=k,count=len(t),nights=len(set(n)),longitude=LONG[k],closest_noon=float(gap)))
    if [b['nights']for b in bins]!=[45,27,36,24,57,45]:raise ValueError('groups')
    return d,r,p,bins
def plan():
    d,r,p,bins=receipt();q=[]
    bank,cls=old_selectors()
    for key,base in [('Bank',bank),('CLS',cls),('VIS',dict(path='rv_neon/data/carmenes_rvs.parquet',columns=['object','bjd'],filters={'object':['J22096-046']}))]:
        v=[x for x in d if x['src']==key]
        timecol='bjd'if key=='VIS'else'BJD';times=sorted(x['jd']for x in v);f=dict(base['filters']);f[timecol]=times
        if key!='VIS':f['recno']=sorted(int(x['key'])for x in v)
        if key=='CLS':
            f['Inst']=['k','j']
            if max(times)>=2454755.5:raise ValueError('EP2')
        if key=='Bank'and max(times)>=2459215.5:raise ValueError('post-2021')
        q.append(dict(src=key,time=timecol,n=len(v),path=base['path'],filters=f,columns=base['columns']+SCIENCE[key].split(),identity=base['columns']))
    if [x['n']for x in q]!=[72,64,59]:raise ValueError('projection')
    if dig(CONTROL)!='3759f09a6b8e25cf5baa03699f36fa55802d44d2c6d8145e7263e1bb4542e478':raise ValueError('GJ411')
    if dig(Path('g687/nightly.csv.gz'))!='62e4f583d8cffadfec02f6ab87538ed2aeaae82dd1b47f4e9d862caff8b959a1':raise ValueError('GJ687')
    return dict(time_lock=CODE,bins=bins,n=195,D=q,reserve=[x['key']for x in r],protected=1119,spent_controls=[str(CONTROL),'g687/nightly.csv.gz'])
def confirm(code):
    v=once(ALLOC,code);q=plan()
    if v['selection']!=q:raise ValueError('allocation')
    print('PASS',len(v['files']),[r['n']for r in q['D']],len(q['reserve']),q['protected'],flush=True)
    return q
def verify_rows(spec,v):
    key=spec['src'];col=spec['time'];n=spec['n']
    if len(v)!=n or any(list(row)!=spec['columns']for row in v):raise ValueError('shape')
    if key=='VIS':refs=prior(0)
    elif key in ('CLS','Bank'):refs=read(DATES/(key.lower()+'.csv.gz'))
    else:raise ValueError('scope')
    expected=sorted((tuple(r[k]for k in spec['identity'])for r in refs if num(r[col])in spec['filters'][col]))
    got=sorted(tuple(str(r[k])for k in spec['identity'])for r in v)
    if len(expected)!=n or got!=expected:raise ValueError('identity '+key)
    if key=='CLS'and any(num(x['BJD'])>=2454755.5 for x in v):raise ValueError('late')
    return sorted(v,key=lambda x:num(x[col]))
def readback(code,spec):
    name=spec['src'];out=OBS/(name+'.csv.gz');proof=json.loads((OBS/(name+'.json')).read_bytes())
    if proof['allocation']!=code or proof['selector']!=spec or dig(out)!=proof['digest']:raise ValueError('receipt')
    return verify_rows(spec,read(out))
def fetch(code):
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items())or H is None:raise ValueError('external registry')
    if RESULT.exists():raise ValueError('completed')
    q=confirm(code)
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    OBS.mkdir(exist_ok=True)
    for spec in q['D']:
        key=spec['src'];p=OBS/(key+'.csv.gz');m=OBS/(key+'.json')
        if not m.exists():
            if p.exists():raise ValueError('partial')
            v,_=local(spec)
            rows=verify_rows(spec,v);write(p,rows);jwrite(m,dict(utc=now(),allocation=code,selector=spec,digest=dig(p)))
        rows=readback(code,spec);print(key,len(rows),dig(p),flush=True)
def load(code):
    q=confirm(code)
    return {spec['src']:readback(code,spec)for spec in q['D']}
if __name__=='__main__':
    if sys.argv[1]=='verify':confirm(sys.argv[2])
    elif sys.argv[1]=='fetch':fetch(sys.argv[2])
    elif sys.argv[1]=='calendar':print([t['n']for t in plan()['D']])
    else:raise ValueError('mode')
