"""Pinamonti 2023 HARPS-N. Project only target labels then this star's BJD and record identity."""
from jr_dates import parse_tsv,GUARDS,ENDPOINT,local
from nv_base import *
import sys
G=Path('gaps');LOCK=G/'time_lock.json';DATES=G/'dates';CAT='J/A+A/677/A122/mjump';SJ=Path('spjoint')
def old_selectors():
    bank=dict(id='bank',path='legacy/data/rv/rvbank2/table4.parquet',columns='Target recno BJD'.split(),filters=dict(Target=['GJ849']),n=75)
    cls=dict(id='cls',path='legacy/data/rv/cls6.parquet',columns='CPS Inst ObID BJD recno'.split(),filters=dict(CPS=['hip109388']),n=135)
    return [bank,cls]
def requests_only():
    return dict(prior=old_selectors(),endpoint=ENDPOINT,table=CAT,label_fields=['recno','Target'],all_n=371,allowed=['GJ849','GL849','GLIESE849','HIP109388','BD055715','J22096046','849'],host='GJ 849',fields=['recno','Target','BJD'],possible_n=[93,94],first=2458268.,last=2459215.,guards=GUARDS)
def recipe(group):
    r=requests_only()
    v=[x for x in group if re.sub('[^0-9A-Z]','',x['Target'].upper())in r['allowed']]
    if not len(v)in r['possible_n']or len(set(x['Target']for x in v))!=1:raise ValueError('label or count '+str(len(v)))
    ids=sorted(int(x['recno'])for x in v);a=np.array(ids);parts=np.split(a,np.flatnonzero(np.diff(a)>1)+1)
    expr=','.join(str(u[0])if len(u)==1 else str(u[0])+'..'+str(u[-1])for u in parts)
    return v,expr
def verify(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('seal')
    v=json.loads(LOCK.read_bytes())
    if v['selectors']!=requests_only():raise ValueError('selection')
    for k,h in v['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=h:raise ValueError('changed file '+k)
    print('PASS',len(v['files']),v['selectors']['all_n'],v['selectors']['fields'],v['selectors']['possible_n'],flush=True)
    return v['selectors']
def test(r,rows,previous):
    if previous is None:
        if len(rows)!=r['all_n']or any(list(x)!=r['label_fields']for x in rows)or len(set(int(x['recno'])for x in rows))!=len(rows):raise ValueError('label count or fields')
        if len({x['Target']for x in rows})!=3:raise ValueError('target labels')
        return 0.
    v,expr=recipe(previous)
    if len(rows)!=len(v)or any(list(x)!=r['fields']for x in rows):raise ValueError('dates shape')
    if sorted((x['recno'],x['Target'])for x in v)!=sorted((x['recno'],x['Target'])for x in rows):raise ValueError('dates identity')
    d=[num(x['BJD'])for x in rows]
    off=[w for w in [0.,2400000.,2450000.]if all(r['first']<=k+w<=r['last']for k in d)]
    if len(off)!=1:raise ValueError('dates offset')
    return off[0]
def params(r,v):
    if v is None:cols=r['label_fields'];n=r['all_n'];extra={}
    else:
        v2,expr=recipe(v);cols=r['fields'];n=len(v2);extra=dict(recno=expr)
    return {'-source':r['table'],'-out':','.join(cols),'-out.max':str(n+1),'-out.form':'TSV',**extra}
def inspect(code,r,k,v):
    p=DATES/(k+'.csv.gz');m=json.loads((DATES/(k+'.json')).read_bytes())
    if m['lock']!=code or m['out']!=dig(p)or m['query']!=params(r,v):raise ValueError('receipt')
    records=read(p)
    if m['offset']!=test(r,records,v):raise ValueError('reference epoch')
    return records
def assess_previous(t,rows):
    if len(rows)!=t['n']or any(list(x)!=t['columns']for x in rows):raise ValueError('inventory shape')
    if len(set(str(r['recno'])for r in rows))!=len(rows):raise ValueError('recno')
    if any(x[k]not in v for k,v in t['filters'].items()for x in rows):raise ValueError('target')
def old_dates(code,t):
    p=DATES/(t['id']+'.csv.gz');m=DATES/(t['id']+'.json')
    if not m.exists():
        if p.exists():raise ValueError('partial')
        rows,_=local(t);assess_previous(t,rows)
        write(p,rows);jwrite(m,dict(utc=now(),lock=code,selector=t,out=dig(p)))
    state=json.loads(m.read_bytes())
    if state['lock']!=code or state['selector']!=t or state['out']!=dig(p):raise ValueError('receipt')
    records=read(p);assess_previous(t,records)
    print(t['id'],len(records),flush=True)
def run(code):
    r=verify(code);v=None
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('external change')
    DATES.mkdir(exist_ok=True)
    for t in r['prior']:old_dates(code,t)
    for k in ('labels','times'):
        q=params(r,v);p=DATES/(k+'.csv.gz');m=DATES/(k+'.json')
        if m.exists():v=inspect(code,r,k,v);continue
        if p.exists():raise ValueError('partial result')
        receipt=dict(lock=code,query=q,attempts=[],utc=now())
        try:
            for i in range(3):
                h,b=get(ENDPOINT,q,95);receipt['attempts'].append(h)
                if h.get('status')in (403,429):raise ValueError('cooldown')
                if h.get('status')==200 and b.strip().startswith(b'#'):break
                if i<2:time.sleep(8+8*i)
            if h.get('status')!=200:raise ValueError('transport')
            rows=parse_tsv(b,q['-out'].split(','));off=test(r,rows,v)
        except Exception as exc:
            jwrite(m,dict(receipt,problem=type(exc).__name__));raise
        write(p,rows);jwrite(m,dict(receipt,n=len(rows),offset=off,out=dig(p)))
        v=inspect(code,r,k,v)
        print(k,len(rows),dict(Counter(x['Target']for x in rows)),off,flush=True)
        if k=='labels':time.sleep(2.)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':run(sys.argv[2])
    else:raise ValueError('mode')
