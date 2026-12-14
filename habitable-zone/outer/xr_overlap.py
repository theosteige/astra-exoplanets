"""The overlap ledger uses dates plus identities only. Null covariates are never fit here."""
from xr_dates import *
from ro_cross import safeguards,nearest
from xr_geometry import domain
CODE='8c8d162665ed2192c43ff980ee8d4764fa708bba9ce7df5db6882720a92c643c'
CAL=XR/'calendar';TAU=1.02
DEG={'A':-121.64,'K':-155.47,'J':-155.47,'N':-17.88,'H':-70.73}
def night(t,arm):return int(np.floor(t+DEG[arm]/360.))
def dates():return {q['id']:inspect(q,CODE)for q in verify(CODE)}
def instrument_masks():
    z=safeguards()
    for name,tab in [('hd','hd_R'),('gj','gj_328')]:
        rows=read(Path('ropes/timing')/(tab+'.csv'))
        if name=='hd':
            if len(rows)!=98:raise ValueError('prior hd')
            res=[r for r in rows if r['role']=='R']
        else:
            if len(rows)!=130:raise ValueError('prior gj')
            gj={int(r['key'])for r in read('ropes/conditional/calendar.csv')if r['host']=='GJ'and r['role']=='R'}
            res=[r for r in rows if int(r['recno'])in gj]
        if len(res)!=(97 if name=='hd'else 32):raise ValueError('RO reserve')
        z[name+'_reserve']=np.array([num(r['t'])for r in res]);z[name+'_all']=np.array([num(r['t'])for r in rows])
    return z
def same_hn(t,z):
    d={k:nearest(t,g)for k,g in z.items()};mild=['C2','HADES','missing','other','GGr','GPr','hd_reserve','gj_reserve']
    ok=lambda keys:int(all(d[k]>(2.1 if k=='missing'else TAU)for k in keys))
    return dict(**d,unshared_reserve=ok(mild),unshared_all=ok(list(d)))
def match(t,ref):
    ii=np.argmin(abs(np.array(ref)-t));return int(ii),float(abs(t-ref[ii]))
def historical(q):
    out=[];x=[]
    for j,dated in zip(*q['native']):
        obs=j['obs']
        if j['source']!='ESO'or j['instrument']!='ESPRESSO19':raise ValueError('legacy change')
        for a in ('forecast','esp','nights_DACE','nights_ESO','nights_ESOonly'):
            k,delta=match(dated,q[a][1]);w=q[a][0][k]
            if delta>.02:raise ValueError('legacy night')
            s=w.get('obs_publisher_did','').split('ID?')[-1]
            if s:
                if w['target_name']!='G3812355294262255104' or s[:-3]!=obs[:-3]:raise ValueError('timestamp prefix')
                if abs(int(s[-3:])-int(obs[-3:]))>3:raise ValueError('release difference')
            out.append(dict(stage=a,obs=obs,time=dated,clock=q[a][1][k],dt_days=delta,product=s,exact=int(obs==s),action='exclude both'))
        x.append(dated)
    if len(out)!=10 or len(set(x))!=2:raise ValueError('legacy rows')
    return out
def lineage(q):
    rows=[];cross=set()
    for name,vals in [('bank',['HD99492','GJ429']),('dace',['HARPS15','HIRES-POST04','HIRES-PRE04','HIRES','SOPHIE']),('eso',['HD99492','HD099492'])]:
        target={'bank':'Target','dace':'instrument_name','eso':'target_name'}[name]
        for i,(r,t)in enumerate(zip(*q[name])):
            arm=r[target]
            if arm not in vals:raise ValueError('unexpected identity')
            kind='cls994'if arm.startswith('HIRES')else'harps'
            k,dt=match(t,q[kind][1]);z=q[kind][0][k]
            label=r.get('recno',r.get('file_rootname',r.get('obs_publisher_did','')));link=z.get('ObID',z.get('adp_dpid'))
            ident=int(bool(link)and label.split('ID?')[-1]==link)
            if name=='eso'and not ident:
                yy=[(j,w)for j,w in enumerate(q['harps'][0])if w['adp_dpid']==label.split('ID?')[-1]]
                if len(yy)!=1:raise ValueError('wrong ESO product')
                k,z=yy[0];dt=abs(t-q[kind][1][k]);link=z['adp_dpid'];ident=1
            if arm=='GJ429':cross.add(link)
            good=dt<.02 and arm!='SOPHIE'
            if not good and arm not in ('HIRES','SOPHIE'):raise ValueError('unmatched alternate '+name)
            rows.append(dict(src=name,seq=i,target=arm,identity=label,time=t,ref=kind,closest=link,ref_time=q[kind][1][k],dt_days=dt,id_match=ident,dt_match=int(good),action='mask only'))
    if len(cross)!=6 or len(set(r['identity']for r in rows if r['target']=='HARPS15'))!=94:raise ValueError('coverage')
    return rows,cross
def build(q):
    z=instrument_masks();past=historical(q);line,dubious=lineage(q)
    events=[];scope=[];ex=[]
    for h in ('164','994'):
        seg='cls'+h;allkeys=[seg]
        if h=='994':allkeys+=['dace','bank','harps','eso','esp','companion','forecast','native','nights_DACE','nights_ESO','nights_ESOonly']
        resolved=q[seg];times=defaultdict(list)
        for x,t in zip(*resolved):times[(x['Inst'],t)].append(x)
        before=q['prev'][1][0] if h=='994'else np.inf
        old=q['native'][1]if h=='994'else[]
        for r,t in zip(*resolved):
            original=times[r['Inst'],t];arm={'k':'K','j':'J','apf':'A'}[r['Inst']]
            reason=''
            if len(original)>1:
                if len({row['ObID']for row in original})>1:reason='same BJD ambiguous identifier'
                elif int(r['recno'])!=min(int(row['recno'])for row in original):reason='same identifier and BJD'
            if t>before or nearest(t,old)<=TAU:reason='earlier test guard'
            events.append(dict(host=h,src=seg,arm=arm,recno=r['recno'],identifier=r['ObID'],bjd=t,night=night(t,arm),role='X'if reason else'D',exclusion=reason))
        if h=='994':
            for r,t in zip(*q['harps']):
                reason='ambiguous GJ429 alternate'if r['adp_dpid']in dubious else''
                if t>before or nearest(t,old)<=TAU:reason='earlier test guard'
                events.append(dict(host=h,src='harps',arm='H',recno='',identifier=r['adp_dpid'],bjd=t,night=night(t,'H'),role='X'if reason else'D',exclusion=reason))
        blocks=defaultdict(list)
        for r,t in zip(*q['hn'+h]):
            d={k:nearest(t,q[k][1])if k in allkeys else np.nan for k in ['cls164','cls994','companion','dace','bank','harps','eso','esp','forecast','native','nights_DACE','nights_ESO','nights_ESOonly']}
            g=same_hn(t,z);a=night(t,'N');b=min(d[k]for k in allkeys)
            item=dict(host=h,key=r['recno'],bjd=t,night=a,minimum=b,other_host=nearest(t,q['hn'+('164'if h=='994'else'994')][1]),**d,**g)
            blocks[a].append(item)
        for n,batch in blocks.items():
            clean=min(s['minimum']for s in batch)>TAU
            tags={k:min(s[k]for s in batch)for k in ['unshared_reserve','unshared_all']}
            for p in batch:
                role='R'if clean else'X';note=''if clean else'within 1.02 d of archive or companion'
                p.update(**tags,role=role,reason=note)
                scope.append(p);events.append(dict(host=h,src='hn'+h,arm='N',recno=p['key'],identifier='VizieR '+p['key'],bjd=p['bjd'],night=n,role=role,exclusion=note))
    for h in ['164','994']:
        a=[r for r in events if r['host']==h and r['role']=='D'];b=[r for r in events if r['host']==h and r['role']=='R']
        if not a or not b or min(abs(x['bjd']-y['bjd'])for x in a for y in b)<=TAU:raise ValueError('arm leak')
        if len(a)!=len(set((r['arm'],r['identifier'])for r in a))or len(a)!=len(set((r['arm'],r['bjd'])for r in a)):raise ValueError('duplicates')
        for arm in 'KJAHN':
            for role in 'DRX':
                v=[r for r in events if r['host']==h and r['arm']==arm and r['role']==role]
                if not v:continue
                ex.append(dict(host=h,arm=arm,role=role,count=len(v),nights=len(set(r['night']for r in v)),first=min(r['bjd']for r in v),last=max(r['bjd']for r in v)))
    return {'legacy.csv':past,'alternate.csv.gz':line,'roles.csv.gz':events,'guards.csv.gz':scope,'summary.csv':ex}
def status(t):
    for h in ['164','994']:
        d=[r for r in t['roles.csv.gz']if r['host']==h and r['role']=='D']
        r=[r for r in t['guards.csv.gz']if r['host']==h and r['role']=='R']
        n=lambda v:len(set(x['night']for x in v))
        print(h,'D',len(d),n(d),'R',len(r),n(r),'prior',n([v for v in r if v['unshared_reserve']]),'strict',n([v for v in r if v['unshared_all']]),'separate',n([v for v in r if v['other_host']>TAU]),'mindiff',min(v['minimum']for v in r))
def run():
    room();t=build(dates());status(t)
    if CAL.exists():raise ValueError('done')
    room();CAL.mkdir()
    for name,x in t.items():write(CAL/name,x)
if __name__=='__main__':run()
