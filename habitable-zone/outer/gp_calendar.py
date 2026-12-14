"""GJ 849 time-only audit of independent spectra and possible instrument/night roles."""
from gp_dates import *
CODE='87a83091dac5f2cae5ce6b2ef5021cbed32ff31465b50ec06fb327eb79852a8f'
CAL=G/'calendar'
def new():
    terms=verify(CODE)
    for t in terms['prior']:
        p=DATES/(t['id']+'.csv.gz')
        if not p.exists()or not p.with_suffix('').with_suffix('.json').exists():raise ValueError('missing prior receipt')
        old_dates(CODE,t)
    labels=inspect(CODE,terms,'labels',None)
    t=inspect(CODE,terms,'times',labels)
    return t,json.loads((DATES/'times.json').read_bytes())['offset']
def prior(i):
    rows=read(SJ/'epochs'/('p%02d.csv.gz'%i))
    return [x for x in rows if x['star']=='Gl849']
def collect():
    records,offset=new()
    out=[]
    def add(src,k,jd,label,arm,lineage,prior):
        if not 2450000.<jd<2462000.:raise ValueError('clock '+src)
        out.append(dict(src=src,key=str(k),jd=jd,label=label,arm=arm,lineage=str(lineage),prior=prior))
    for r in records:add('GAPS',r['recno'],num(r['BJD'])+offset,r['Target'],'HN','','future')
    for r in prior(0):add('VIS',r['bjd'],num(r['bjd']),r['object'],'V','','bulk')
    original={(r['CPS'],r['Inst'],r['ObID'],r['BJD'])for r in prior(1)}
    for r in read(DATES/'cls.csv.gz'):
        jd=num(r['BJD'])
        original.remove((r['CPS'],r['Inst'],r['ObID'],r['BJD']))
        add('CLS',r['recno'],jd,r['CPS'],r['Inst'].upper(),r['ObID'],'EP1'if jd<2454755.5 else'EP2')
    if original:raise ValueError('CLS')
    har=prior(2)
    for r in har:
        jd=num(r['drs_bjd']);add('DRS',r['adp_dpid'],jd,r['main_id_simbad'],'H'if jd<2457173 else'Q',r['mjd_obs'],'bulk')
    for r in read(DATES/'bank.csv.gz'):
        jd=num(r['BJD']);add('Bank',r['recno'],jd,r['Target'],'H'if jd<2457173 else'Q','','bulk')
    for r in prior(6):
        jd=num(r['t_min'])+2400000.5;eid=r['obs_publisher_did'].split('ID?')[-1]
        add('ESO',eid,jd,r['target_name'],'Q'if jd<2459215.5 else'U',r['t_min'],'early'if jd<2459215.5 else'ProngA')
    for r in read(SJ/'epochs/a01.csv.gz'):
        t0,t1=map(num,(r['mjd_start'],r['mjd_end']))
        if not 0.<t1-t0<.03 or r['target_name']!='Gl849':raise ValueError('CFHT duration or identity')
        add('SP',r['uri'],2400000.5+.5*(t0+t1),r['target_name'],'I',r['obs_id'],'untouched')
    if len(out)!=len(set((r['src'],r['key'])for r in out)):raise ValueError('source key')
    return out
def cross():
    foreign=defaultdict(list)
    for path in ['north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint1151/withheld.csv','yields/masks/schedule.csv.gz']:
        for r in read(Path(path)):
            if r['role']not in ('R','reserve','closed-exclude','possible-test'):continue
            tag=r.get('instrument',r.get('inst','VIS'))
            t=num(r.get('jd',r.get('time_jd',r.get('bjd'))))
            if not 2445000.<t<2465000.:raise ValueError('comparison time')
            if tag in ('VIS','CARMENES','CARM-VIS'):foreign['V'].append(t)
            if tag in ('HN','HARPSN','HARPS-N','HARPN_3.0.1'):foreign['HN'].append(t)
    if [len(foreign[k])for k in ['V','HN']]!=[247,181]:raise ValueError('other holds')
    return foreign
def differences(rows):
    a=sorted([x for x in rows if x['src']=='DRS'],key=lambda r:r['jd'])
    b=sorted([x for x in rows if x['src']=='Bank'],key=lambda r:r['jd'])
    e=[x for x in rows if x['prior']=='early']
    if list(map(len,(a,b,e)))!=[75,75,26]:raise ValueError('counts')
    d={x['key']:x for x in e};q=[]
    for v,w in zip(a,b):
        s=86400.*(v['jd']-w['jd'])
        if abs(s)>15. or v['arm']!=w['arm']or min(b,key=lambda x:abs(x['jd']-v['jd']))['key']!=w['key']:raise ValueError('alternate reduction')
        u=d.pop(v['key'],None)
        if u is not None and abs(u['jd']-v['jd'])>.02:raise ValueError('alternate start')
        q.append(dict(adp=v['key'],bank=w['key'],drs_bjd=v['jd'],bank_bjd=w['jd'],arm=v['arm'],delta_seconds=s,eso_mjd_start=u['lineage']if u else''))
    if d:raise ValueError('extra early spectra')
    return q
def near(when,vals):
    return float(min(abs(when-x)for x in vals))if len(vals)else 1.e9
def guard(rows):
    foreign=cross();old=[x['jd']for x in rows if x['src']!='GAPS']
    ep=[x['jd']for x in rows if x['prior']=='EP2']
    future=[x['jd']for x in rows if x['prior']=='ProngA'];ir=[x['jd']for x in rows if x['src']=='SP']
    if list(map(len,(ep,future,ir)))!=[71,23,1025]:raise ValueError('closed records')
    for r in rows:
        t=r['jd'];src=r['src'];existing=near(t,old);other=near(t,foreign.get(r['arm'],[]))
        delta=[near(t,lst)for lst in (ep,future,ir)]
        held=min(delta)
        prev=r['prior'];role='X';why='alternative'
        if prev in ('EP2','ProngA','untouched'):role='P';why=prev
        elif src=='GAPS':
            if existing<=1.02:why='previous nights'
            elif other<=1.02:why='other HN reserve'
            else:role='R';why='GAPS only'
        elif src in ('VIS','CLS','Bank'):
            if held<=1.02:why='reserved date'
            elif other<=1.02:why='other VIS reserve'
            else:role='D';why='one reduction'
        r.update(old=existing if src=='GAPS'else'',same_instrument=other if other<1.e8 else'',ep2=delta[0],prongA=delta[1],ir=delta[2],role=role,reason=why)
    ordered=sorted(rows,key=lambda r:r['jd']);n=0
    for i,r in enumerate(ordered):
        if i==0 or r['jd']-ordered[i-1]['jd']>.55:n+=1
        r['coincident']=n
    for key in sorted(set((x['src'],x['arm'])for x in rows)):
        g=[r for r in ordered if (r['src'],r['arm'])==key];n=0
        for i,r in enumerate(g):
            if i==0 or r['jd']-g[i-1]['jd']>.55:n+=1
            r['night']=n
    for r in rows:
        if r['role']=='D'and min(r[k]for k in ['ep2','prongA','ir'])<=1.02:raise ValueError('closed intervals')
        if r['role']=='R'and (r['old']<=1.02 or r['same_instrument']<=1.02):raise ValueError('future overlap')
    return rows
def summarize(rows):
    keys=('src','arm','prior','role','reason')
    g=defaultdict(list)
    for r in rows:g[tuple(r[k]for k in keys)].append(r)
    return [dict(zip(keys,group),n=len(v),nights=len(set(r['night']for r in v)),start=min(r['jd']for r in v),end=max(r['jd']for r in v))for group,v in sorted(g.items())]
def tables():
    q=collect();d=differences(q);g=guard(q)
    return {'overlap.csv':d,'records.csv.gz':g,'roles.csv':summarize(g)}
def run():
    data=tables();CAL.mkdir(exist_ok=True)
    for k,rows in data.items():
        out=CAL/k
        if out.exists():raise ValueError('existing '+k)
        write(out,rows)
    print((CAL/'roles.csv').read_text())
if __name__=='__main__':run()
