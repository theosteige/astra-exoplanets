"""Execute the sealed early-sector search and signed controls. Does not fetch data."""
from ih_check import *

def planets(tic):
    table=[q for q in read(Y/'primary.csv.gz')if int(q['tic_id'].split()[-1])==tic]
    tces=[(t['tceid'],num(t['period']),num(t['period_err'],0.))for t in read(Y/'tce.csv')if int(t['tic'])==tic]
    if tic==12652442:tces.extend((t['tceid'],t['period'],t['period_err'])for t in json.loads((Y/'secondary.json').read_bytes())['public_tces'])
    known=[(t['pl_name'],num(t['pl_orbper']),num(t['pl_orbpererr1'],0.))for t in table]
    if tic==428238233:known.append(('GJ 4276 inner alternative',13.352/2.,.003))
    return known+tces,num(table[0]['st_rotp'])
def alias(t,prior,span):
    facts,rot=prior
    p=t['period'];h=t['hours']/24.
    marks=[]
    for name,period,sigma in facts:
        for factor in [1./j for j in range(2,13)]+list(range(1,33)):
            if abs(p-period*factor)<=max(1.5*p*h/span,3.*sigma*factor,.0001*p):
                marks.append(name+'*%.8g'%factor)
    t['prior']='|'.join(marks)
    t['rotation_hint']=bool(any(abs(p*k/rot-1.)<.04 for k in [.5,1,2,3,4]))
def positive(vs,tic,pars,ref):
    p,c,h=[num(ref[k])for k in ('period','t0_btjd','window_h')];h/=24.
    a,_=refit(vs,p,c,h,1,pars[0])
    b,v,_=study(vs,pars)
    truth=[f for f in b if f['sign']==1 and phase(f,vs,p,c,h)]
    top=next((i+1 for i,w in enumerate(b)if w in truth),0)
    direct=bool(a['n']>=2 and a['sector_support']>=2 and a['z']>=5. and a['sap_z']>=2.)
    blind=bool(any(q['joint_z']>=5. and q['local_sector_support']>=2 for q in truth))
    print('control',tic,'fixed',round(a['z'],3),'blind',len(truth),'rank',top,'gate',direct,blind,flush=True)
    return dict(tic=tic,name=ref['host'],period=p,t0=c,hours=24*h,direct=direct,blind=blind,matches=len(truth),rank=top,
        blind_best=truth[0]['joint_z']if truth else None,opposite=-a['z'],**a),[dict(tic=tic,**q)for q in b],[dict(tic=tic,**q)for q in v]
def execute(code,folder,out):
    snapshots=receipts(code,folder)
    if out.exists()or not out.resolve().is_relative_to(Path.cwd()):raise ValueError('fresh output required')
    out.mkdir(parents=True)
    refs={int(t['tic']):t for t in read('control_corrected_summary.csv')}
    ctrl={int(t['tic']):tuple(num(t[k])for k in ['rad','mass','p_in','p_out'])for t in read('target_list.csv')if int(t['tic'])in CONTROLS}
    stars={int(t['tic']):tuple(num(t[k])for k in ['rad','mass','p0','p1'])for t in read(Y/'power.csv')if int(t['tic'])in HOSTS}
    pool=defaultdict(list);obs=[];skip=[]
    # All 17 archival FITS hashes are checked by receipts() before any score is computed.
    for snap in snapshots:
        x=snap['selection'];tic=x['tic']
        raw,r=verify(folder,x,code,True)
        if raw is None:
            skip.append(dict(tic=tic,sector=x['sector'],failure=r['failure']));continue
        try:v=setup(x,raw)
        except ValueError as exc:
            if x['role']=='control':raise
            skip.append(dict(tic=tic,sector=x['sector'],failure=str(exc)));continue
        pool[tic].append(v)
        obs.append(dict(tic=tic,sector=x['sector'],role=x['role'],sha=r['sha256'],cadences=r['fields']['good'],n_bin=len(v['t']),crowd=r['fields']['crowd'],
             hourly_white_ppm=v['noise'][0]*1.e6*np.sqrt(24*v['dt']),btjd_start=v['t'][0],btjd_end=v['t'][-1]))
    write(out/'observations.csv',obs)
    positive_stats=[];cf=[];cv=[]
    for k in CONTROLS:
        row,f,v=positive(pool[k],k,ctrl[k],refs[k]);positive_stats.append(row);cf+=f;cv+=v
    write(out/'controls.csv',positive_stats);write(out/'control_peaks.csv.gz',cf);write(out/'control_trials.csv',cv)
    calibration=bool(sum(x['direct']for x in positive_stats)>=2 and any(x['blind']for x in positive_stats))
    fits=[];vol=[];events=[];power=[]
    for k in HOSTS:
        vs=pool[k]
        if len(vs)<2:
            skip.append(dict(tic=k,sector=None,failure='insufficient independent visits'));continue
        f,v,e=study(vs,stars[k]);prior=planets(k)
        for q in f:alias(q,prior,vs[-1]['t'][-1]-vs[0]['t'][0])
        fits.extend(dict(tic=k,**q)for q in f)
        vol.extend(dict(tic=k,**q)for q in v)
        events.extend(dict(tic=k,**q)for q in e)
        power.extend(diagnostics(vs,stars[k],k))
        print('science',k,'trials',sum(t['examined']for t in v),'top',[(s,round(max([t['joint_z']for t in f if t['sign']==s],default=0.),3))for s in (1,-1)],flush=True)
    total=sum(t['bound']for t in vol)
    for q in fits:
        q['gauss_bound']=min(1.,float(total*ndtr(-q['joint_z'])))
        q['eligible']=bool(not(q['bank_fail']or q['local_fail']or q['prior'])and q['gauss_bound']<.01)
    bright=max([t['joint_z']for t in fits if t['sign']==-1 and t['eligible']],default=0.)
    for t in fits:t['promote']=bool(t['eligible']and t['sign']==1 and calibration and t['joint_z']>bright)
    fits.sort(key=lambda f:-f['joint_z'])
    for k,rows in [('trials.csv',vol),('peaks.csv.gz',fits),('events.csv.gz',events),('diagnostics.csv',power)]:
        if rows:write(out/k,rows)
    def summary(t):
        return {k:t[k]for k in ('tic','ticket','period','t0','sign','hours','joint_z','local_n','local_radius','local_drop','local_sap_z','bank_fail','local_fail','prior','rotation_hint')}
    leading=[summary(next(t for t in fits if t['sign']==s and t['tic']==k))for s in (1,-1)for k in HOSTS if any(t['sign']==s and t['tic']==k for t in fits)]
    z=dict(allocation=code,skips=skip,calibration=calibration,control_direct=sum(t['direct']for t in positive_stats),control_blind=sum(t['blind']for t in positive_stats),
        tested=sum(t['examined']for t in vol),signed_grid=total,retained=len(fits),bright=bright,leading=leading,
        promotions=[summary(t)for t in fits if t['promote']])
    jwrite(out/'summary.json',z);print('phase scoring',calibration,z['tested'],z['signed_grid'],len(z['promotions']),flush=True)
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Supply the registered SHA-256.')
    execute(sys.argv[1],Y/'discovery',Y/'screen')
