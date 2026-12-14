"""Observing-only roles and cadence, including anti-joins with existing blind tests. No spectra."""
from yr_calendar import *
ACTIVE=[S,G,A]
def knear():
    p=Path('../k2/tmp/knear/directions.csv')
    if dig(p)!='47a17157c3c1abe00accad0ee226e0f45c38b30c9bdb3d1f7c356541bf837c83':raise ValueError('knear')
    targets=read(p);q=[]
    if len(targets)!=31:raise ValueError('knear length')
    for r in read(YR/'stars.csv'):
        def coords(x):
            a=num(x['ra16']);b=num(x['dec16'])
            return np.array([[a+(k-2016.)*num(x['pmra'],0.)/3600000./np.cos(np.radians(b)),b+(k-2016.)*num(x['pmdec'],0.)/3600000.]for k in [1999,2000,2015,2016,2019,2020,2023,2025,2027]])
        def gap(x):
            v=coords(x)
            return min(float(np.min(sj.angle(r,v[:,0],v[:,1],yr)))for yr in [1999,2000,2015,2016,2019,2020,2023,2025,2027])
        j,e=min((gap(x),i)for i,x in enumerate(targets))
        if not j>=400. or any(x['tid']==r['tic']or x['GAIA']==r['source_id']for x in targets):raise ValueError('collision')
        q.append(dict(name=r['hostname'],matched=targets[e]['epic'],separation=j,mask=dig(p)))
    save('knear.csv',q);print('K2 minimum',min(x['separation']for x in q))
def crossdates():
    d=defaultdict(list);r=defaultdict(list)
    for p in ['north/parts.csv','quiet/parts.csv']:
        for x in read(p):
            val=jd(x['time_jd'])
            ins=x['instrument'].upper().replace('-','')
            k='HN'if ins=='HARPSN'else'VIS'if ins.startswith('CARM')else'SP'if ins=='SPIROU'else ins
            if x['role']=='reserve':r[k].append(val)
            if x['role']=='discovery':d[k].append(val)
    for x in read('xm/final_roles.csv.gz'):
        if x['role']=='R':r[x['inst']].append(jd(x['bjd']))
        if x['role']=='D':d[x['inst']].append(jd(x['bjd']))
    for v in read('joint1151/withheld.csv'):r['VIS'].append(jd(v['bjd']))
    d['VIS']+=[jd(v['bjd'])for v in read('joint725/dr.csv')if v['use']=='1']
    d['SP']+=[jd(v['approx_jd'])for v in read('joint1151/potential.csv')]
    return d,r
def govern(d):
    prev,old=prior(d);m,ids=masks(d);cards=facility(d,m,ids)
    past,reserve=crossdates();rows=[]
    def add(star,key,ref,t,inst,sub,proposed,extra='',mask=None):
        # The raw BJD value is retained as an exact key where no record ID is available.
        date=jd(t);offset={'SP':.5,'MX':.4,'IRD':.4,'NEID':.3,'NR':1.}.get(inst,0.)
        night=int(date-2400000.-offset);near=closest(date,prev[star])
        same=closest(date,past[inst]);sealed=closest(date,reserve[inst])
        tags=instrument_masks(m,inst,night)if mask is None else mask.split()
        reason=extra
        if proposed=='R'and near<=1.02:reason=reason or'prior host'
        if proposed=='R'and (same<=1.02 or tags):reason=reason or'other instrument assignments'
        if proposed in ('D','R')and (sealed<=1.02 or any(z.startswith('R')for z in tags)):reason=reason or'same instrument reserve'
        if proposed=='D'and inst=='SP':
            guard=old[S]['HA-dr']+old[S]['p3har']+old[S]['wolf6-HIRES']
            if closest(date,guard)<=1.04:reason=reason or'prior optical timing'
        if proposed=='D'and star in [G,A]:
            guard=[y for col,v in old[star].items()if col.startswith('HIRES')for y in v]
            if closest(date,guard)<=1.02:reason=reason or'prior HIRES timing'
        rows.append(dict(star=star,tag=key,id=ref,stated=t,jd=date,night=night,inst=inst,sub=sub,proposed=proposed,role='X'if reason else proposed,reason=reason,prior_gap=near,same_inst_D=same,same_inst_R=sealed,masks=' '.join(tags)))
    for star,code in CAR.items():
        for x in d['dr1']:
            if x['object']!=code:continue
            add(star,'dr1',x['bjd'],x['bjd'],'VIS',code,'D')
    for x in cards:
        if x['inst']=='SP':
            add(S,x['tag'],x['key'],x['jd'],'SP','Gl406','D','position'if not x['pos']else'',x['masks'])
        elif x['inst']=='NR':
            add(x['host'],x['tag'],x['key'],x['jd'],'NR',x['tag'],'R','position'if not x['pos']else'',x['masks'])
        elif x['inst']=='NEID':
            add(x['host'],x['tag'],x['key'],x['jd'],'NEID',x['tag'],'X','inventory only')
    for key,who,inst in [('wolf8',S,'MX'),('t1468m',F,'MX'),('hd',A,'HN'),('t521',T,'ESPRESSO')]:
        for x in d[key]:
            add(who,key,x['recno'],jd(x['BJD']),inst,x.get('Arm')or key,'R')
    for x in d['lofar']:
        if x['Inst']!='HARPSN':continue
        t=jd(x['BJD'])
        # Reserve all HN dates absent from the 164 prior HADES records. Only exact rediscoveries may enter discovery.
        gap=closest(t,old[G]['HADES'])
        add(G,'lofar',x['recno'],x['BJD'],'HN','HARPSN','D'if gap<=.02 else'R')
    for x in d['ltt']:
        if x['Inst']in ('HARPN','HARPS'):add(L,'ltt',x['recno'],x['BJD'],'HN'if x['Inst']=='HARPN'else'HA',x['Inst'],'D')
    for x in d['t1685']:
        if x['Inst']=='IRD':add(B,'t1685',x['recno'],x['BJD'],'IRD','IRD','R')
    for x in read('north/time/v04.csv'):add(T,'v04',x['recno'],x['time_jd'],'IRD','IRD','D')
    # Fail closed by whole instrument-night, including both detector arms and every CFHT sub-exposure.
    def whole():
        bad={(z['star'],z['inst'],z['night'])for z in rows if z['role']=='X'}
        for z in rows:
            if z['role']!='X'and (z['star'],z['inst'],z['night'])in bad:z.update(role='X',reason='shared excluded night')
    whole()
    for z in rows:
        if z['role']!='D':continue
        other=[a['jd']for a in rows if a['role']=='R'and(a['star']==z['star']or a['inst']==z['inst'])]
        if closest(z['jd'],other)<=1.05:z.update(role='X',reason='prospective test adjacency')
    whole()
    if len({(r['star'],r['tag'],r['id'])for r in rows})!=len(rows):raise ValueError('duplicate row')
    return rows
def prepare():
    d=load();rows=govern(d);short=[]
    for star in ACTIVE+[L,F,B,T]:
        for inst in sorted(set(v['inst']for v in rows if v['star']==star)):
            v=[x for x in rows if x['inst']==inst and x['star']==star]
            item=dict(star=star,inst=inst,scope='consider'if star in ACTIVE and inst not in ['NEID','NR']else'inventory',all=len(v),days=len(set(x['night']for x in v)))
            for arm in ['D','R','X']:
                q=[x for x in v if x['role']==arm];t=sorted(set(x['night']for x in q))
                item.update({arm:len(q),arm+'_n':len(t),arm+'_span':max(t)-min(t)if t else 0,arm+'_runs':1+sum(np.diff(t)>45)if t else 0})
            item['why']=json.dumps(dict(Counter(x['reason']for x in v if x['role']=='X')),sort_keys=True)
            short.append(item);print(star,inst,item['days'],item['D'],item['D_n'],item['R'],item['R_n'],item['R_span'],item['why'])
    save('schedule.csv.gz',rows);save('counts.csv',short)
    return rows,short
if __name__=='__main__':knear();prepare()
