"""Post-selection discovery data checks. Original score and thresholds are immutable."""
from gd_score import *
from xg_replay import audit,DATA,CODE,SCREEN,verify,validate,setup,refit,challenge,ls,read
from scipy.stats import chi2
def reference():
    clock=next(t for t in read(SCREEN/'peaks.csv.gz')if t['tic']=='233193964' and t['ticket']=='21')
    if clock['promote']!='False' or float(clock['period'])!=P or abs((EPOCH-2457000)-float(clock['t0']))>1.e-9:raise ValueError('clock')
    pre=json.loads((OUT/'scope.json').read_bytes())
    if pre['scripts']['gd_tess.py']!=digest(__file__)or digest('outerrv/integrity.json')!=pre['xg']:raise ValueError('changed')
    audit()
    return float(clock['t0']),float(clock['hours'])/24
def stats(events,channel):
    y,e,z=ls.joint(events,channel)
    a=np.asarray([v[channel]for v in events]);s=np.asarray([v[channel+'_err']for v in events])
    chi=np.sum(((a-np.average(a,weights=1/s**2))/s)**2)
    return dict(n=len(a),depth=y*1e6,error=e*1e6,z=z,Q=chi,p_heterogeneity=chi2.sf(chi,len(a)-1))
def write_frame(records,name):
    tab=pd.DataFrame(records);full=OUT/(name+'.csv')
    csv=tab.to_csv(index=False,float_format='%.9g')
    if full.exists()and full.read_text()!=csv:raise ValueError('mismatch '+name)
    if not full.exists():full.write_text(csv)
    return tab
def rerun():
    c,h=reference();vs=[]
    for x in validate(CODE)[0]:
        if x['tic']!=233193964:continue
        if x['role']!='D':raise ValueError('unused sector')
        raw,_=verify(DATA,x,CODE,True);vs.append(setup(x,raw))
    if len(vs)!=22:raise ValueError('visits')
    r,events=refit(vs,P,c,h,1,.4183)
    assert len(events)==9 and abs(r['z']-7.96531279)<1.e-5
    used={v['cycle']:v for v in events}
    grid=np.concatenate([v['t']for v in vs]);first=math.ceil((min(grid)-c)/P);last=math.floor((max(grid)-c)/P)
    cov=[]
    for n in range(first,last+1):
        ct=c+n*P;near=np.min(abs(grid-ct));a=used.get(n,{})
        u=dict(cycle=n,btjd=ct,nearest_min=1440*near,n4=int(sum(abs(grid-ct)<=h/2)),fit=n in used,sector=a.get('sector'))
        if a:
            for k in ('pdc','sap','sky','x','y'):
                u[k+'_z']=a[k]/a[k+'_err']
                if k in ('pdc','sap'):u[k+'_ppm']=a[k]*1e6;u[k+'_err_ppm']=a[k+'_err']*1e6
        cov.append(u)
    win=write_frame(cov,'coverage')
    a=dict(hours=24*h,local_ppm=r['ppm'],local_err_ppm=r['err_ppm'],sign=1)
    nuisance=challenge(vs,a,events)
    out=[]
    for method,table in [('local',events),('nuisance',nuisance)]:
        for label,mask in [('all',lambda e:True),('early',lambda e:e['sector']<=26),('late',lambda e:e['sector']>26),
            ('omit25',lambda e:e['sector']!=25),('omit47',lambda e:e['sector']!=47),
            ('omit25and47',lambda e:e['sector']not in [25,47]),
            ('quiet_sky',lambda e:abs(used[e['cycle']]['sky']/used[e['cycle']]['sky_err'])<3.)]:
            table1=[e for e in table if mask(e)]
            for k in ('pdc','sap'):out.append(dict(method=method,part=label,channel=k,**stats(table1,k)))
    q=write_frame(out,'stability')
    offsets=[]
    for d in np.arange(-30,30.01,.5):
        u,b=refit(vs,P,c+d/24,h,1,.4183)
        if len(b)<4:continue
        z=dict(hours=24*h,local_ppm=u['ppm'],local_err_ppm=u['err_ppm'],sign=1)
        challenge(vs,z,b);offsets.append(dict(shift_hours=d,n=u['n'],pdc=u['z'],sap=u['sap_z'],stress=z['nuisance_z'],raw_stress=z['nuisance_sap']))
    shift=write_frame(offsets,'offsets')
    aliases=[]
    for k in [1,2,3,4,5]:
        alt=P/k;u,b=refit(vs,alt,c,h,1,.4183);extra=[v for v in b if v['cycle']%k!=0]
        row=dict(divisor=k,period=alt,n=len(b),pdc=u['z'],sap=u['sap_z'],added=len(extra))
        for key in ('pdc','sap'):
            if extra:row['additional_'+key]=ls.joint(extra,key)[2]
        aliases.append(row)
    a=write_frame(aliases,'divisors')
    print('cycles',first,last,'covered',int(win.fit.sum()))
    print(q[q.part.isin(['all','omit25and47','quiet_sky'])].round(3).to_string(index=False))
    print(a.round(2).to_string(index=False))
if __name__=='__main__':
    import math
    rerun()
