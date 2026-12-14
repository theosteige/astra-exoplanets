"""Disjoint date scenarios for six public RV systems. No velocity or quality fields."""
from xm_precheck import *
from nv_roster import hz,K
from collections import Counter
GUARD=1.02
G12='Gliese 12';G35='GJ 3512';G97='GJ 9773';G46='GJ 463';T12='TOI-1266';L31='LHS 3154'
TARGETS=[G12,G35,G97,G46,T12,L31]
def closegap(t,old):
    if not len(old):return np.inf
    return np.min(np.abs(np.asarray(old)-t))
def validate():
    auth(AUTH)
    eco=dates('eso');e1=dates('e1')
    so={q['obs_publisher_did'].split('?')[-1]:num(q['t_min'])+2400000.5+.5*num(q['t_exptime'])/86400. for q in eco}
    if len(so)!=35 or not all(x['dp_id']in so and x['instrument']=='ESPRESSO'for x in e1):raise ValueError('ESO keys')
    log=[]
    def contrast(tag,a,b,n,limit):
        a=np.asarray(a);b=np.asarray(b)
        m=abs(a[:,None]-b)
        ok=(m.min(1)<=limit)
        if ok.sum()!=n or len(set(m.argmin(axis=1)[ok]))!=n:raise ValueError((tag,n,ok.sum(),len(set(m.argmin(axis=1)[ok]))))
        log.append(dict(pair=tag,n1=len(a),n2=len(b),n=n,limit=limit,dmax=m.min(1)[ok].max()))
    contrast('ESPRESSO 17 spent vs ESO keys',[num(t['bjd'])for t in e1],[so[t['dp_id']]for t in e1],17,.012)
    get=lambda tag,arm:[num(x['BJD'])for x in dates(tag)if x.get('Inst',x.get('Arm'))==arm]
    for k in ['DRS','sBART']:
        contrast('ESO vs ESPRESSO '+k,list(so.values()),get('g12o','ESPRESSO_'+k),35,.012)
    contrast('HARPS-N duplicate reductions',get('g12o','HARPSN_sBART'),get('g12o','HARPSN_DRS'),76,1.e-7)
    old=defaultdict(list)
    old[G12]+=list(so.values())+get('g12o','ESPRESSO_DRS')+get('g12o','ESPRESSO_sBART')
    for who,label,tid in [(G12,'G  32-5','GJ12'),(G97,'Wolf 1014','HIP109638')]:
        a=[num(q['drs_bjd'])for q in dates('har')if q['main_id_simbad'].replace(' ','')==label.replace(' ','')]
        b=[num(q['BJD'])for q in dates('bank')if q['Target']==tid]
        contrast(who+' prior HARPS pairs',a,b,7 if who==G12 else 4,.001)
        old[who].extend(a+b)
    for tag,name,n in [('x3512',G35,176),('x9773',G97,105),('x463',G46,144)]:
        d=[num(y['bjd'])for y in dates('dr1')if y['object']==CAR[name]]
        contrast(name+' primary VIS vs DR1',get(tag,'VIS'),d,n,1.e-5)
        old[name]+=d
    old[T12]+=[num(t['bjd'])for t in dates('dr1')if t['object']==CAR[T12]]
    contrast('LHS HPF vs indicators',[num(t['BJD'])for t in dates('l3154')],[num(t['BJD'])for t in dates('l3154i')],67,1.e-6)
    if [(t['BJD'],t['recno'])for t in dates('l3154')]!=[(t['BJD'],t['recno'])for t in dates('l3154i')]:raise ValueError('aux pairing')
    n1=dates('neid_ep1');n2=dates('neid_ep2')
    if set(t['cntr']for t in n1)&set(t['cntr']for t in n2) or set(t['l2filename']for t in n1)&set(t['l2filename']for t in n2)or max(num(t['bjd_tdb'])for t in n1)>=min(num(t['bjd_tdb'])for t in n2):raise ValueError('NEID E2 duplicate')
    old[T12]+=[num(t['bjd_tdb'])for t in n1+n2]
    if any(abs(num(t['bjd_tdb'])-2400000.5-num(t['obsmjd']))>.08 for t in n1+n2):raise ValueError('NEID dates')
    return log,old
def grouped():
    r=defaultdict(list);d=defaultdict(list)
    for v in read('quiet/parts.csv')+read('north/parts.csv'):
        kind=v['instrument'];family='VIS'if kind.startswith('CARM')else'HN'if kind.replace('-','')=='HARPSN'else kind
        if v['role']=='reserve':r[family].append(num(v['time_jd']))
        if v['role']=='discovery':d[family].append(num(v['time_jd']))
    d['VIS'].extend(num(v['bjd'])for v in read('joint725/dr.csv')if v['use']=='1')
    d['VIS'].extend(num(v['bjd_proxy'])for v in read('quiet/historical.csv.gz')if v['host']=='GJ 1151'and v['instrument']=='CARMENES')
    if len(d['VIS'])!=126:raise ValueError('old discovery nights')
    d['VIS'].extend(num(v['bjd'])for v in dates('dr1'))
    if len(r['VIS'])!=97 or len(r['HN'])!=28 or len(r['IRD'])!=7:raise ValueError('old reservations')
    return d,r
def register():
    pairs,old=validate()
    spent,reserve=grouped()
    active=[]
    def add(host,tag,key,bjd,facility,label,role,reason,secondary=False):
        epoch=num(bjd)
        if not 2450000<epoch<2462000:raise ValueError('scale')
        off={'MX':.4,'IRD':.4,'NEID':.3,'HPF':.25}.get(facility,0.)
        active.append(dict(host=host,tag=tag,id=key,bjd=bjd,night=math.floor(epoch-off),inst=facility,label=label,role=role,reason=reason,
                           aux=int(secondary),old_gap=closegap(epoch,old[host]),other_D=closegap(epoch,spent[facility]),other_R=closegap(epoch,reserve[facility])))
    for host,label in CAR.items():
        for v in dates('dr1'):
            if v['object']!=label:continue
            role='D'if host in (G35,G97,G46)else'X'
            add(host,'dr1',v['bjd'],v['bjd'],'VIS',label,role,'DR1 old discovery'if role=='D'else'old controls only')
    for k in ['neid_ep1','neid_ep2']:
        for row in dates(k):add(T12,k,row['cntr'],row['bjd_tdb'],'NEID',row['l2filename'],'D','spent control')
    lhs=sorted(set(math.floor(num(t['BJD'])-.25)for t in dates('l3154')))
    split=lhs[len(lhs)*2//3]
    for tag,host,_,_,flag,facility in VIZ:
        for row in dates(tag):
            b=row['BJD'];t=num(b);k=row.get(flag,facility);j=facility;isaux=False
            if tag.startswith('x'):
                j='VIS'if k in ['VIS','NIR']else'IRD'
                isaux=k=='NIR'
                if t>max(old[host])+GUARD:role,why='R','later than DR1'
                elif k=='IRD'and closegap(t,old[host])>GUARD:role,why='R','distinct instrument'
                else:role,why='X','historic epoch'
            elif tag=='g12o':
                j='HN'if 'HARPSN'in k else 'VIS' if k=='CARMENES' else 'ESPRESSO'
                role,why=('X','ESPRESSO not eligible')if j=='ESPRESSO'else('D','optical')
                isaux=k.endswith('_sBART')
                if closegap(t,old[host])<=GUARD:role,why='X','ESPRESSO or old HARPS night'
            elif tag in ['g12m','t1266']:
                j='MX';role,why='R','independent instrument';isaux=k.lower()=='blue'
                if closegap(t,old[host])<=GUARD:role,why='X','past night'
            elif tag.startswith('l3154'):
                j='HPF';isaux=tag.endswith('i')
                role='D'if math.floor(t-.25)<split else'R';why='chronological'
            else:raise ValueError('scope')
            add(host,tag,row['recno'],b,j,k,role,why,isaux)
    def drop(t,label):t.update(role='X',reason=label)
    # Earlier programmes retain their original exposure rights including different objects on the same night.
    for x in active:
        if x['role']!='X'and x['other_R']<=GUARD:drop(x,'prior reserve of instrument')
        if x['role']=='R'and min(x['other_D'],x['old_gap'])<=GUARD:drop(x,'old discovery')
    # Unique MX arm reservation preferred over a duplicate optical night.
    mx=[num(t['bjd'])for t in active if t['tag']=='g12m'and t['role']=='R']
    for t in active:
        if t['tag']=='g12o'and t['role']=='D'and closegap(num(t['bjd']),mx)<=GUARD:drop(t,'prefer disjoint MX')
    # Protect Gl 12 optical D on any coincident CARMENES nights of other stars.
    for t in active:
        if t['role']!='R':continue
        a=[num(s['bjd'])for s in active if s['role']=='D'and (s['host']==t['host']or s['inst']==t['inst'])]
        if closegap(num(t['bjd']),a)<=GUARD:drop(t,'proposed D night')
    # Companion row protection. A second pipeline, color or activity value cannot count as another visit.
    for v in active:
        if not v['aux']or v['role']=='X':continue
        if not any(t['host']==v['host']and t['role']==v['role']and not t['aux']and t['inst']==v['inst']and t['night']==v['night']for t in active):drop(v,'no primary')
    for x in active:
        if x['role']!='R':continue
        a=[num(s['bjd'])for s in active if s['role']=='D'and(s['host']==x['host']or s['inst']==x['inst'])]
        if min(x['old_gap'],x['other_D'],x['other_R'],closegap(num(x['bjd']),a))<=GUARD:raise ValueError('overlap')
    return pairs,active
def summary():
    a,v=register();cover=[]
    for target in TARGETS:
        z=[r for r in v if r['host']==target and not r['aux']]
        for key in ['D','R','X']:
            for inst in sorted({t['inst']for t in z if t['role']==key}):
                t=[h for h in z if h['inst']==inst and h['role']==key]
                b=np.asarray([num(x['bjd'])for x in t])
                cover.append(dict(host=target,role=key,arm=inst,n=len(t),nights=len(set(s['night']for s in t)),span=np.ptp(b),min_old=min(x['old_gap']for x in t),min_other_R=min(x['other_R']for x in t),min_other_D=min(x['other_D']for x in t)))
        print(target,[(x['role'],x['arm'],x['nights'],round(x['span'],1))for x in cover if x['host']==target and x['role']!='X'])
    for f,y in [('consistency.csv',a),('provisional.csv.gz',v),('coverage.csv',cover)]:
        p=XM/f
        if not (XM/'allocation.json').exists():write(p,y)
        elif read(p)!=[{k:str(s)for k,s in r.items()}for r in y]:raise ValueError('changed '+f)
if __name__=='__main__':summary()
