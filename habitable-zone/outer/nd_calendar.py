"""Only count pre-authorized nights. Validate dates and protect every older same-target RV exposure."""
from nd_dates import *
from sj_dates import product
CODE='25c0725900a10c03248732d45cadfad75a930beb00166a019e04f37e645ac004'
PLAN=ND/'plan'
def load():
    m=verify(CODE);q={}
    for s in m['selectors']['projections']:
        k=s['id'];g=DAT/(k+'.json');p=DAT/(k+'.csv.gz');r=json.loads(g.read_bytes())
        if r['registration']!=CODE or r['sha256']!=dig(p)or r['count']!=s['count']:raise ValueError('integrity '+k)
        a=read(p)
        if len(a)!=r['count']or any(list(u)!=s['fields']for u in a):raise ValueError('field '+k)
        q[k]=a
    return q
def jd(t):
    u=num(t)
    if 0<u<30000:u+=2450000.
    if 30000<u<72000:u+=2400000.
    if not 2430000<u<2462000:raise ValueError('BJD reference')
    return u
def mjd(s,duration=0.):
    u=num(s)+2400000.5+num(duration,0.)/172800.
    if not 2430000<u<2462000:raise ValueError('MJD reference')
    return u
def hist(d):
    old=defaultdict(lambda:defaultdict(list))
    def add(s,k,z):
        a=list(z)
        if not a or not min(a)>2430000 or not max(a)<2462000:raise ValueError('times '+s+' '+k)
        old[s][k].extend(a)
    for s in LOOK:add(s,'DR1',(jd(x['bjd'])for x in d['dr1']if x['object']==CAR[s]))
    for s,id in [(BA,'gl699'),(LA,'95735')]:add(s,'CLS',(jd(x['BJD'])for x in d['cls']if x['CPS']==id))
    for k in ['p3har','p3es']:add(BA,k,(mjd(x['t_min'],x['t_exptime'])for x in d[k]))
    for k in ['HARPS','NIRPS']:
        for role in ['ep1','ep2']:add(BA,'south_'+role+'_'+k,(mjd(x['t_min'])for x in d['south']if x['inst']==k and x['arm']==role))
    add(BA,'HARPSbank',(jd(x['BJD'])for x in d['bank']))
    add(BA,'HARPS',(jd(x['drs_bjd'])for x in d['har']))
    add(BA,'HARPS-MJD',(mjd(x['mjd_obs'])for x in d['har']))
    add(BA,'DACE',(mjd(x['obs_start_mjd'])for x in d['dace']))
    add(BA,'earlier-ESPRESSO',(jd(x['bjd'])for x in d['e1']))
    add(SF,'Tal',(jd(x['bjd'])for x in d['tal']))
    add(BA,'SPIRou',(jd(x['approx_bjd'])for x in read('spirou/allocation.csv.gz')if x['star']=='Gl699'))
    previous=read('spirou/epochs/previous.csv.gz')
    cases={product(x['uri']):mjd(x['mjd_start'])for k in range(6)for x in read('spjoint/epochs/m%02d.csv.gz'%k)}
    for s,k in [(LA,'Gl411'),(SF,'GJ3378')]:
        before={x['key']for x in previous if x['source'].endswith('/'+k+'_vfits_headers.csv')}
        if {product(z['uri'])for z in d[k]}!=before:raise ValueError('SPIRou keys')
        ts=[]
        for r in d[k]:
            token=product(r['uri'])
            if num(r['bjd'],0)>0:ts.append(jd(r['bjd']))
            elif num(r['mjdmid'],0)>0:ts.append(mjd(r['mjdmid']))
            elif token in cases:ts.append(cases[token])
            else:raise ValueError('unresolved time '+token)
        add(s,'SPIRou',ts)
    return old
def closest(a,b):
    if len(a)==0 or len(b)==0:raise ValueError('empty dates')
    t=np.asarray(a);u=np.sort(np.asarray(b))
    j=np.searchsorted(u,t)
    return np.minimum(abs(t-u[np.clip(j,0,len(u)-1)]),abs(t-u[np.clip(j-1,0,len(u)-1)]))
def compare(d,old):
    pairs=[]
    def check(name,a,b):
        g=closest(a,b);pairs.append(dict(comparison=name,na=len(a),nb=len(b),maxgap=max(g),same_minute=sum(g<1/1440.),within002=sum(g<.02),within102=sum(g<=1.02)))
    for x in ['earlier-ESPRESSO','DACE']:check(x+' v ESPRESSO',old[BA][x],old[BA]['p3es'])
    for x in ['HARPSbank','HARPS-MJD']:check(x+' v HARPS',old[BA][x],old[BA]['HARPS'])
    for z in ['ep1','ep2']:check('south '+z+' v HARPS',old[BA]['south_'+z+'_HARPS'],old[BA]['p3har'])
    return pairs
def save(path,rows):
    p=PLAN/path
    if p.exists():
        if read(p)!=[{k:str(v)for k,v in r.items()}for r in rows]:raise ValueError('inconsistent calendar '+path)
    else:
        p.parent.mkdir(exist_ok=True,parents=True);write(p,rows)
def inspect(d,old):
    cats={q['hostname']:q for q in read(ND/'stars.csv')}
    mapid={str(x[0]):n for n,x in LOOK.items()}
    table={r['cntr']:mapid[r['cluster_id']]for r in d['clusters']}
    old_id={r['cntr']for r in d['other']+read('yields/dates/neid.csv.gz')}
    old_l2={r['l2filename']for r in d['other']+read('yields/dates/neid.csv.gz')}
    days={int(num(r['obsmjd']))for r in d['other']}
    if old_id&set(table)or old_l2&{r['l2filename']for r in d['neid']}:raise ValueError('old allocation')
    if len(table)!=544 or set(table)!={x['cntr']for x in d['neid']}:raise ValueError('catalog')
    nd=[];vf=[];coinc=[];log=[]
    dated=[]
    for p in ['north/parts.csv','quiet/parts.csv']:
        dated.extend(jd(x['time_jd'])for x in read(p)if x['role']=='reserve'and x['instrument']in ('CARMENES','CARM-VIS'))
    dated.extend(jd(x['bjd'])for x in read('xm/final_roles.csv.gz')if x['inst']=='VIS'and x['role']=='R')
    dated.extend(jd(x['bjd'])for x in read('joint1151/withheld.csv'))
    dated.extend(jd(x['jd'])for x in read('yields/masks/schedule.csv.gz')if x['inst']=='VIS'and x['role']=='R')
    if len(dated)!=247:raise ValueError('earlier CARMENES dates '+str(len(dated)))
    for star in LOOK:
        rows=[x for x in d['neid']if table[x['cntr']]==star]
        x=cats[star];age=np.array([mjd(r['obsmjd'],r['exptime'])for r in rows])
        timer=np.array([datetime.datetime.strptime(r['l2filename'],'neidL2_%Y%m%dT%H%M%S.fits').replace(tzinfo=datetime.timezone.utc).timestamp()/86400.+40587. for r in rows])
        starts=np.asarray([num(r['obsmjd'])for r in rows]);err=abs(timer-starts)*86400.
        night=starts.astype(int)
        expect={BA:['GJ699','TIC 325554331'],LA:['HD 95735'],NE:['TIC 188589164'],SF:['TIC 322347050']}[star]
        sim={BA:'NAME Barnards star',LA:'HD  95735',NE:'G 180-18',SF:'G 192-13'}[star]
        qid='HD 95735'if star==LA else 'Gaia DR2 '+x['source_id']
        dt=angle(x,np.array([num(r['tcsrad'])for r in rows]),np.array([num(r['tcsdecd'])for r in rows]),2000+(age-2451545.)/365.25)
        dq=angle(x,np.array([num(r['qrad'])for r in rows]),np.array([num(r['qdecd'])for r in rows]),1991.25 if star==LA else 2015.5)
        gaps={k:closest(age,ts)for k,ts in old[star].items()}
        close=np.min(np.asarray(list(gaps.values())),axis=0);bad=set(night[close<=1.02])
        hrset=set(n for n,r in zip(night,rows)if r['obsmode']=='hr')
        for label,dist in gaps.items():
            coinc.append(dict(star=star,source=label,older=len(old[star][label]),oldn=len(set(int(t-2400000.)for t in old[star][label])),same_minute=sum(dist<1./1440.),within_hour=sum(dist<1./24.),within102=sum(dist<=1.02),hitnights=len(set(night[dist<=1.02])&hrset)))
        for j,r in enumerate(rows):
            checks={'mode':r['obsmode']=='hr','id':r['qobject']==r['sciobj']==qid and r['object']in expect and r['simbadmainid']==sim,
                    'queue':dq[j]<=6.,'tcs':dt[j]<=60.,'duration':30<=num(r['exptime'])<=3600.,'clock':err[j]<=2.,'history':night[j]not in bad}
            reject=' '.join(k for k,v in checks.items()if not v)
            nd.append(dict(star=star,inst='N',id=r['cntr'],label=r['l2filename'],jd=age[j],night=night[j],version=r['swversion'],queue=dq[j],tcs=dt[j],clock=err[j],gap=close[j],shared=int(night[j]in days),earlier=' '.join(k for k,v in gaps.items()if v[j]<=1.02),reject=reject))
        vis=[r for r in d['dr1']if r['object']==CAR[star]];t=np.array([jd(r['bjd'])for r in vis])
        near=closest(t,sum([v for k,v in old[star].items()if k!='DR1'],[]))if len(old[star])>1 else np.full(len(t),np.inf)
        reserve=closest(t,dated)
        if len(set(t))!=len(t):raise ValueError('DR1 duplicates')
        labels=np.floor(t-2400000.).astype(int)
        veto=set(labels[(near<=1.02)|(reserve<=1.02)])
        for j,r in enumerate(vis):
            reject=' '.join(k for k,v in [('same-star',near[j]<=1.02),('earlier-reserve',reserve[j]<=1.02),('night',labels[j]in veto)]if v)
            vf.append(dict(star=star,inst='V',id=r['bjd'],label=r['object'],jd=t[j],night=labels[j],gap=near[j],reserved=reserve[j],reject=reject))
        ok=[r for r in nd if r['star']==star and not r['reject']];clean={r['night']for r in ok};visok=[r for r in vf if r['star']==star and not r['reject']]
        log.append(dict(star=star,total=len(rows),hr_nights=len(hrset),clear_dates=len(hrset-bad),eligible=len(ok),nights=len(clean),shared=len(clean&days),unique=len(clean-days),V_total=len(vis),V_eligible=len(visok),V_nights=len({r['night']for r in visok}),min_gap=min(r['gap']for r in ok),max_clock=max(err)))
    return nd,vf,coinc,log
def run_plan():
    d=load();h=hist(d);q=compare(d,h);nd,vf,coinc,log=inspect(d,h)
    for a in log:print(a)
    for b in [nd,vf]:print(Counter(x['reject']for x in b))
    for key,a in [('pairs.csv',q),('neid.csv.gz',nd),('vis.csv.gz',vf),('overlap.csv',coinc),('eligible.csv',log)]:save(key,a)
if __name__=='__main__':run_plan()
