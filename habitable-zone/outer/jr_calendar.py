"""No spectra or velocities. Relate journal epochs to the earlier SPIRou split and quantify leverage."""
from jr_dates import *
from nv_roster import K
CODE='d20e1ac01a167a95f64588f12e252ea7e5d5aa20ac060869e9d40024700dbc90'
LAYERS=('rv','dtemp','bl');KNOWN=(1.6339,69.57);T0=(2460115.047,2460097.87);KV=(5.10,4.11)
def exact(p,v):
    a=[{k:str(t)for k,t in x.items()}for x in v]
    if p.exists():
        if read(p)!=a:raise ValueError('changed result '+str(p))
    else:write(p,v)
def inspected():
    v={}
    for x in verify(CODE):
        k=x['id'];f=OUT/(k+'.csv.gz');g=OUT/(k+'.json');z=json.loads(g.read_bytes())
        if z['output']!=dig(f)or z['registered']!=CODE or z['n']!=x['n']:raise ValueError('receipt '+k)
        v[k]=read(f)
        if len(v[k])!=x['n']or not all(list(y)==x['columns']for y in v[k]):raise ValueError('shape '+k)
        if k in LAYERS:
            add=offset(k,[float(y['BJD'])for y in v[k]])
            if add!=z['offset']:raise ValueError('offset '+k)
            for y in v[k]:y['jd']=num(y['BJD'])+add
    return v
def past():
    p=read('spirou/epochs/previous.csv.gz');ids={z['key']for z in p};known={z['key']for z in p if z['bjd']}
    missing=ids-known;filled=set();allnight=set();ep2=set()
    for z in p:
        if not z['bjd']:continue
        t=num(z['bjd'])-2400000.5
        for n in (math.floor(t-.012),math.floor(t+.012)):
            allnight.add(n)
            if 'ep2'in z['source'].lower():ep2.add(n)
    for f in sorted(Path('spjoint/epochs').glob('m??.csv.gz')):
        for z in read(f):
            filled.add(product(z['uri']));day=math.floor(float(z['mjd_start']))
            allnight.add(day);ep2.add(day)
    if len(ids)!=9752 or len(missing)!=270 or missing!=filled:raise ValueError('prior nights')
    return ids,allnight,ep2
def match():
    v=inspected();prior,allnight,ep2=past();optical=np.array([float(r['bjd'])for r in v['carm']]+[float(r['BJD'])for r in v['bank']]+[float(r['drs_bjd'])for r in v['har']])
    if np.max(abs(np.sort(optical[10:14])-np.sort(optical[14:])))>.02:raise ValueError('HARPS mismatch')
    allocated=read('spirou/allocation.csv.gz');a=[z for z in allocated if z['star']=='GJ4274']
    labels={z['key']for z in a};extra={product(z['uri'])for z in v['cadc']}
    if len(labels)!=533 or len(extra)!=12 or labels&(prior|extra)or extra&prior:raise ValueError('reused exposures')
    future={int(num(z['mjd_start']))for z in v['cadc']}
    if len(future)!=3 or min(future)<=max(int(r['night'])for r in a):raise ValueError('timing')
    groups=defaultdict(list)
    for z in a:groups[int(z['night'])].append(z)
    if len(groups)!=134:raise ValueError('night count')
    era={n:{r['decision']for r in z}for n,z in groups.items()};modes={n:next(iter(v))for n,v in era.items()}
    sub={z['key']:z for z in read('spirou/epochs/s05.csv.gz')for z in [dict(z,key=product(z['uri']))]}
    if set(sub)!=labels or any(len(t)!=1 for t in era.values()):raise ValueError('original partition')
    jd={n:[num(z['approx_bjd'])for z in g]for n,g in groups.items()};mean={n:np.mean(t)for n,t in jd.items()}
    spD={int(x['night'])for x in allocated if x['decision']=='D'};spR={int(x['night'])for x in allocated if x['decision']=='R'}
    if spD&spR:raise ValueError('global SP overlap')
    jvd={int(x['night'])for x in read('joint1151/potential.csv')}
    others={int(x['night'])for x in allocated if x['decision']=='D'and x['star']!='GJ4274'}
    m=defaultdict(dict)
    for k in LAYERS:
        for x in v[k]:
            t=x['jd'];near=[n for n,u in mean.items()if abs(u-t)<.05]
            if len(near)!=1:raise ValueError('ambiguous '+k)
            n=near[0];delta=(t-mean[n])*86400
            if n in m[k]or abs(delta)>480:raise ValueError('mismatch '+k)
            m[k][n]=dict(index=x['recno'],tag=x['BJD'],bjd=t,delta_sec=round(delta,5))
    out=[];use=[];count=[]
    for n in sorted(groups):
        role=modes[n];gap=min(abs(mean[n]-optical));uv=groups[n]
        if role=='R'and(n in spD|jvd or gap<1.02):role='X'
        row=dict(night=n,original=modes[n],role=role,products='|'.join(z['key']for z in uv),n_exp=len(uv),sp_mean=mean[n],optical_gap=round(gap,5),other_legacy=int(n in allnight),legacy_ep2_or_undated=int(n in ep2),other_sp_D=int(n in others),other_jv_D=int(n in jvd))
        for k in LAYERS:
            for field in ('index','tag','bjd','delta_sec'):row[k+'_'+field]=m[k].get(n,{}).get(field,'')
        if row['rv_index']:
            if not row['dtemp_index']:raise ValueError('missing dTemp')
            for k in LAYERS:
                if not row[k+'_index']:continue
                use.append(dict(role=role,night=n,table=k,recno=row[k+'_index'],raw=row[k+'_tag'],bjd=row[k+'_bjd'],products=row['products']))
        out.append(row)
    for r in ('D','R','X'):
        u=[x for x in out if x['role']==r];y=[x for x in u if x['rv_index']]
        c=dict(role=r,original_nights=len(u),rv=len(y),dtemp=sum(bool(x['dtemp_index'])for x in u),bl=sum(bool(x['bl_index'])for x in u),paired_bl=sum(bool(x['bl_index'])for x in y),raw_products=sum(x['n_exp']for x in y),max_diff_sec=max(abs(x['rv_delta_sec'])for x in y),days=round(np.ptp([x['rv_bjd']for x in y]),3),min_optical=min(x['optical_gap']for x in y))
        c.update({k:sum(x[k]for x in y)for k in ('other_legacy','legacy_ep2_or_undated','other_sp_D','other_jv_D')});count.append(c)
    if [row['rv']for row in count]!=[57,49,22]:raise ValueError('role change')
    return out,use,count
def design(t,stress,omit=None):
    a=[np.ones(len(t)),(t-t.mean())/np.ptp(t)]
    for p in (*KNOWN,*((4.57,2.285,365.2569)if stress else ())):
        if p!=omit:a+=[np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)]
    return np.column_stack(a)
def leverage(v):
    star=next(x for x in read(J/'stars.csv')if x['hostname']==HOST)
    p=np.geomspace(num(star['pin']),num(star['pout']),192);m=num(star['st_mass']);ph=np.arange(64)*np.pi/64
    out=[];control=[]
    for r in ('D','R'):
        t=np.array([x['rv_bjd']for x in v if x['role']==r and x['rv_index']])
        for stress in [0,1]:
            b=design(t,stress);P=np.eye(len(t))-b@np.linalg.pinv(b)
            theta=(t[:,None]-t.mean())*2*np.pi/p[None,:]
            x=(P@np.sin(theta))[:,:,None]*np.cos(ph)+(P@np.cos(theta))[:,:,None]*np.sin(ph)
            phase=np.sqrt((x*x).sum(axis=0));rms=np.sqrt((phase**2).mean(axis=1))
            for noise in [4.,5.2,7.]:
                for size in [3,5,8,10]:
                    q=phase*K(size,p,m)[:,None]/noise
                    out.append(dict(role=r,stress=stress,noise=noise,earth_mass=size,n=len(t),low10=round(np.percentile(q,10),5),median=round(np.median(q),5),high90=round(np.percentile(q,90),5),z4area=round(np.mean(q>=4.),5),z6area=round(np.mean(q>=6.),5)))
                for i,w in enumerate(KNOWN):
                    a=design(t,stress,w);s=-np.sin(2*np.pi*(t-T0[i])/w);sig=np.linalg.norm(s-a@np.linalg.lstsq(a,s,rcond=None)[0])*KV[i]/noise
                    control.append(dict(role=r,stress=stress,noise=noise,n=len(t),P=w,K=KV[i],z=round(sig,5)))
    return out,control
def main():
    out,use,count=match();power,controls=leverage(out)
    for key,rows in [('schedule',out),('identifiers',use),('counts',count),('leverage',power),('positive',controls)]:exact(J/(key+'.csv'),rows)
    print('views',len(out),len(use),len(power),len(controls))
    for c in count:print(c)
    for z in power:
        if z['noise']==5.2 and z['stress']==1:print(z['role'],z['earth_mass'],z['low10'],z['median'],z['high90'])
if __name__=='__main__':main()
