"""Guard the fixed GJ 411 D re-use and the two D-only recovery paths. No access to any NEID archive."""
from op_calendar import *
from hw_dates import local
from jr_release import once
import pyarrow as pa,os
ALLOC=A/'allocation.json';PRE=A/'preflight';CONF=A/'confirm.json';OBS=A/'discovery';RESULT=A/'results'
REUSE=N/'adapter/nightly.csv.gz'
LONGITUDE={'A':-121.64,'J':-155.48,'N':-111.6,'V':-2.55,'S':5.70}
FIXED=['N','V','S','J','A']
def night(t,i):return np.floor(np.asarray(t)+LONGITUDE[i]/360.).astype(int)
def binning(rows):
    out=[]
    for key,expected in zip(FIXED,[33,257,103,146,170]):
        v=[r for r in rows if r['inst']==key]
        t=np.array(sorted(num(x['jd'])for x in v))
        dt=np.diff(t)
        n=night(t,key);counts=len(set(n))
        if not np.array_equal(np.diff(n)!=0,dt>.55)or counts!=expected:raise ValueError('night disagreement')
        gap=np.min(abs((t+LONGITUDE[key]/360.+.5)%1.-.5))
        if gap<.22:raise ValueError('near noon')
        out.append(dict(inst=key,count=len(t),JDday=len(set(np.floor(t))),MJDday=len(set(np.floor(t-.5))),local=counts,connected=days(t),east_deg=LONGITUDE[key],min_noon_gap=gap,shortest_split=min(dt[np.diff(n)!=0]),longest_join=max(dt[np.diff(n)==0])))
    return out
def plan():
    rows=gate(align(assemble()))
    if [{k:str(v)for k,v in r.items()}for r in rows]!=read(CAL/'record.csv.gz'):raise ValueError('calendar drift')
    new=[x for x in rows if x['possible']=='D?'];old=[x for x in rows if x['possible']=='D']
    fresh=[x for x in rows if x['possible']=='R']
    if not(len(old)==347 and len(new)==593 and len(fresh)==70 and all(x['source']=='ND'and x['inst']=='N'for x in fresh)):raise ValueError('count')
    if min(min(x[k]for k in ('delta_R','delta_D','delta_X','delta_IR'))for x in new)<=1.02 or min(x['delta_R']for x in new+old)<=186.:raise ValueError('guard')
    bins=binning(old+new);sop=[x for x in new if x['source']=='sophie'];cls=[x for x in new if x['source']=='CLS']
    if not(len(sop)==106 and len(cls)==487):raise ValueError('new exposure')
    ref=read(OUT/'sophie.csv.gz');ids={z['recno']:z['BJD']for z in ref if z['recno']in {x['key']for x in sop}}
    if len(ids)!=106:raise ValueError('SOPHIE IDs')
    v=np.array(sorted(map(int,ids)))
    parts=np.split(v,np.flatnonzero(np.diff(v)>1)+1)
    expr=','.join(str(u[0])if len(u)==1 else str(u[0])+'..'+str(u[-1])for u in parts)
    q={'-source':'J/A+A/625/A17/table2','recno':expr,'-out.max':'107','-out.form':'TSV'}
    fields='recno BJD RV e_RV FWHM BIS IHa logRHK zpoint'.split()
    if fields!=[r['key']for r in read(A/'dictionary.csv')if r['path']==q['-source']]:raise ValueError('SOPHIE fields')
    s=dict(id='sophie',url=ENDPOINT,params=q,identity=['recno','BJD'],science=fields,expect=ids,n=len(ids))
    c=dict(id='cls',path='legacy/data/rv/cls6.parquet',filters={'CPS':['95735'],'Inst':['j','apf'],'BJD':sorted(x['jd']for x in cls),'recno':sorted(int(x['key'])for x in cls)},identity='CPS Inst ObID BJD recno'.split(),science='CPS Inst ObID BJD recno RVel e_RVel SVal cts'.split(),n=len(cls))
    if dig(REUSE)!='908975686fbc31cd7d749337f797f774be8b211414051acd532ce124d8b244f2'or dig(Path('g687/nightly.csv.gz'))!='62e4f583d8cffadfec02f6ab87538ed2aeaae82dd1b47f4e9d862caff8b959a1':raise ValueError('spent input')
    return dict(time_lock=CODE,experiment='OP_GJ411',existing_D=[71,276],reuse_nights=[30,252],new_D=[s,c],reserve_only=[x['id']if 'id'in x else x['key']for x in fresh],night_bins=bins)
def check_plan(code):
    v=once(ALLOC,code);q=plan()
    if q!=v['requests']:raise ValueError('selection drift')
    print('PASS',len(v['files']),len(q['reserve_only']),[r['n']for r in q['new_D']],sum(r['local']for r in q['night_bins']),flush=True)
    return q
def identity(t,rows,fields):
    if len(rows)!=t['n']or any(list(x)!=fields for x in rows):raise ValueError('row count or schema')
    if t['id']=='sophie':
        if {x['recno']:x['BJD']for x in rows}!=t['expect']:raise ValueError('SOPHIE records')
    elif t['id']=='cls':
        old=[x for x in read(N/'dates/cls.csv.gz')if x['CPS']=='95735'and int(x['recno'])in t['filters']['recno']]
        canon=lambda x:(x['CPS'],x['Inst'],x['ObID'],float(x['BJD']),int(x['recno']))
        if sorted(map(canon,old))!=sorted(map(canon,rows)):raise ValueError('CLS records')
    else:raise ValueError('data source')
def receive(t,code,release=None):
    phase='science'if release else'identity';directory=OBS if release else PRE
    directory.mkdir(exist_ok=True);p=directory/(t['id']+'.csv.gz');m=directory/(t['id']+'.json')
    fields=t[phase];rec=dict(phase=phase,utc=now(),allocation=code,second=release,id=t['id'],requests=[])
    if m.exists():
        proof(t,code,release);return
    if p.exists():raise ValueError('partial data')
    try:
        if t['id']=='sophie':
            q=dict(t['params'],**{'-out':','.join(fields)})
            for i in range(3):
                h,b=get(t['url'],q,95);rec['requests'].append(h)
                if h.get('status')in (403,429):raise ValueError('cooldown')
                if h.get('status')==200 and b.strip().startswith(b'#'):break
                if i<2:time.sleep(8.+8.*i)
            if h.get('status')!=200:raise ValueError('transport')
            v=parse_tsv(b,fields)
        elif t['id']=='cls':
            v,_=local(dict(t,columns=fields))
            rec['source']=t['path'];v.sort(key=lambda r:int(r['recno']))
        else:raise ValueError('unknown source')
        identity(t,v,fields)
    except Exception as ex:
        jwrite(m,dict(rec,error=type(ex).__name__));raise
    write(p,v);jwrite(m,dict(rec,out=dig(p),n=len(v)));proof(t,code,release)
    print(phase,t['id'],len(v),dig(p),flush=True)
def proof(t,code,release=None):
    phase='science'if release else'identity';directory=OBS if release else PRE
    p=directory/(t['id']+'.csv.gz');m=directory/(t['id']+'.json')
    r=json.loads(m.read_bytes())
    if r['phase']!=phase or r['allocation']!=code or r['second']!=release or r['out']!=dig(p)or r['id']!=t['id']:raise ValueError('receipt')
    identity(t,read(p),t[phase])
    return dict(name=t['id'],sha=dig(p),metadata=dig(m),n=t['n'])
def authorized(code,release):
    q=check_plan(code);d=once(CONF,release)
    if d['allocation']!=code or d['evidence']!=[proof(t,code)for t in q['new_D']]:raise ValueError('preflight mismatch')
    return q
def main():
    mode,*a=sys.argv[1:]
    if mode=='verify':check_plan(*a);return
    if mode=='confirm':authorized(*a);return
    if any(dig(Path('..')/k)!=v for k,v in GUARDS.items()):raise ValueError('other protocols')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if mode=='probe':
        if OBS.exists()or CONF.exists():raise ValueError('closed')
        for t in check_plan(*a)['new_D']:receive(t,*a)
    elif mode=='fetch':
        for t in authorized(*a)['new_D']:receive(t,*a)
    else:raise ValueError('mode')
if __name__=='__main__':main()
