"""Retry two failed calendar projections with exactly the same VizieR fields and selectors."""
from yr_meta_count import CODE
from yr_dates import *
EX=YR/'time_public.json';KEYS=['wolf6','t1468c']
def change():
    sel=verify(CODE)['selectors']['public']
    inp=[Path('yr_meta_public.py'),Path('yr_meta_count.py'),TL]+[DAT/(k+'.json')for k in KEYS]+[DAT/(k+e)for k in ['wolf7','wolf8']for e in ('.csv.gz','.json')]
    q=[t for t in sel if t['id']in KEYS]
    if [x['id']for x in q]!=KEYS:raise ValueError('keys')
    return dict(registration=CODE,scope='Retry exactly two failed date-only projections. No additional rows or fields. At most two attempts per table for transport errors only. Receipt and sanitized date and instrument records under new names. The catalog declares TOI-1468 channel label Arm applies only to tableb3, so accept blank values in tableb2. Retain Wolf 359 raw BJD text. Test full JD, BJD minus 2400000 or 2450000 only. Require an unambiguous supported time base with at least ten paired MAROON-X dates inside 0.02 d and a match to HIRES, otherwise quarantine anomalous labels. Mixed origins are diagnostic only. No other fields and no velocities.',files={str(f):dig(f)for f in inp},requests=q)
def auth(h):
    if dig(EX)!=h:raise ValueError('amendment')
    q=json.loads(EX.read_bytes());q.pop('utc')
    if q!=change():raise ValueError('projection')
    print('PASS',len(q['files']),len(q['requests']),sum(r['count']for r in q['requests']),flush=True);return q
def parse2(q,b):
    z=[k for k in b.decode('utf8',errors='replace').splitlines()if not k.startswith('#')and k.strip()]
    if len(z)<3 or z[0].split('\t')!=q['fields']:raise ValueError('columns')
    j=next((i for i,y in enumerate(z)if re.fullmatch(r'[\s-]+',y)),None)
    if j is None:raise ValueError('separator')
    rows=[]
    for s in z[j+1:]:
        vals=[e.strip()for e in s.split('\t')]
        if len(vals)!=3:raise ValueError('width')
        r=dict(zip(q['fields'],vals))
        if not r['recno'].isdigit()or not re.fullmatch(r'[0-9.]{1,21}',r['BJD'])or not re.fullmatch(r'[a-zA-Z0-9_.+ ()/\-]{0,46}',vals[2]):raise ValueError('value shape')
        if not vals[2]and q['id']!='t1468c':raise ValueError('instrument')
        rows.append(r)
    if sorted(int(x['recno'])for x in rows)!=list(range(1,q['count']+1)):raise ValueError('count')
    return rows
def score(q,rows):
    t=np.array([num(r['BJD'])for r in rows])
    if q['id']=='t1468c':
        if np.all((t>2450000)&(t<2462000))and all(not r['Arm']for r in rows):return dict(offset=0,instrument='CARMENES')
        return dict(problem='TOI-1468 origin or Arm')
    by={}
    for inst in sorted(set(r['Inst']for r in rows)):
        a=np.array([num(r['BJD'])for r in rows if r['Inst']==inst])
        by[inst]=dict(n=len(a),n_0=int(sum((a>2440000)&(a<2462000))),n_2400000=int(sum((a>40000)&(a<62000))),n_2450000=int(sum((a>0)&(a<12000))))
    tests=[]
    for offset in (0,2400000,2450000):
        if not np.all((t+offset>2440000)&(t+offset<2462000)):continue
        d=dict(offset=offset)
        for inst,tab in [('MAROON','wolf8'),('HIRES','wolf7')]:
            a=np.array([num(r['BJD'])+offset for r in rows if inst in r['Inst'].upper()])
            b=np.unique([num(r['BJD'])for r in read(DAT/(tab+'.csv.gz'))])
            d[inst]=int(sum(np.min(abs(b[:,None]-a),axis=1)<=.02))if len(a)else 0
        if d['MAROON']>=10 and d['HIRES']>=1:tests.append(d)
    if len(tests)==1:return dict(by=by,**tests[0])
    return dict(problem='Wolf 359 quarantine',by=by)
def replay(h):
    for q in auth(h)['requests']:
        f=DAT/(q['id']+'_retry.csv.gz');p=DAT/(q['id']+'_retry.json')
        if f.exists()or p.exists():raise ValueError('exists')
        d=dict(registration=h,original=CODE,attempts=[])
        for i in range(2):
            a,b=get(q['base'],q['params'],70);d['attempts'].append(a)
            if a.get('status')==429:
                jwrite(p,dict(d,problem='cooldown'));raise RuntimeError('429')
            if a.get('status')==200:break
            if i==0:time.sleep(5)
        try:
            if a.get('status')!=200:raise ValueError('transport')
            rows=parse2(q,b);write(f,rows);d.update(sha256=dig(f),count=len(rows),**score(q,rows))
        except ValueError as e:d['problem']=str(e)[:32]
        print(q['id'],{k:v for k,v in d.items()if k not in ['registration','attempts','original']},flush=True);jwrite(p,d);time.sleep(2)
if __name__=='__main__':
    action=sys.argv[1]
    if action=='seal':
        if EX.exists():raise ValueError('sealed')
        jwrite(EX,dict(change(),utc=now()));print(dig(EX));auth(dig(EX))
    elif action=='verify':auth(sys.argv[2])
    elif action=='retry':replay(sys.argv[2])
    else:raise ValueError('mode')
