"""Complementary known-host orbital discovery screen, signed, with independent detrending."""
from ih_apply import positive
from ih_check import diagnostics
from xg_stress import *
from xg_fetch import *
def execute(code,folder,out):
    snapshots=receipts(code,folder)
    if out.exists()or not out.resolve().is_relative_to(Path.cwd()):raise ValueError('fresh output required')
    out.mkdir(parents=True)
    refs={int(t['tic']):t for t in read('control_corrected_summary.csv')}
    ctrl={int(t['tic']):tuple(num(t[k])for k in ['rad','mass','p_in','p_out'])for t in read('target_list.csv')if int(t['tic'])in CONTROLS}
    stars={int(t['tic']):(num(t['st_rad']),num(t['st_mass']),num(t['pin']),min(120.,num(t['pout'])))for t in read(Y/'hosts.csv')if int(t['tic'])in HOSTS}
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
    fits=[];vol=[];events=[];power=[];nuisance=[]
    for k in HOSTS:
        vs=pool[k]
        if len(vs)<2:
            skip.append(dict(tic=k,sector=None,failure='insufficient independent visits'));continue
        f,v,e=study(vs,stars[k]);prior=prior_rows(k);lookup=defaultdict(list)
        for t in e:lookup[t['ticket']].append(t)
        for q in f:
            evs=lookup[q['ticket']]
            annotate(q,evs,prior,vs[-1]['t'][-1]-vs[0]['t'][0])
            nuisance.extend(dict(tic=k,ticket=q['ticket'],**row)for row in challenge(vs,q,evs))
        fits.extend(dict(tic=k,**q)for q in f)
        vol.extend(dict(tic=k,**q)for q in v)
        events.extend(dict(tic=k,**q)for q in e)
        power.extend(diagnostics(vs,stars[k],k))
        print('science',k,'trials',sum(t['examined']for t in v),'top',[(s,round(max([t['joint_z']for t in f if t['sign']==s],default=0.),3))for s in (1,-1)],flush=True)
    total=sum(t['bound']for t in vol)
    combined=total+370837218624
    for q in fits:
        q['gauss_bound']=min(1.,float(combined*ndtr(-q['joint_z'])))
        q['eligible']=bool(not(q['bank_fail']or q['local_fail']or q['prior'])and q['gauss_bound']<.01 and q['clearance']and q['nuisance_pass'])
    bright=max([t['joint_z']for t in fits if t['sign']==-1 and t['eligible']],default=0.)
    for t in fits:t['promote']=bool(t['eligible']and t['sign']==1 and calibration and t['joint_z']>bright)
    fits.sort(key=lambda f:-f['joint_z'])
    for k,rows in [('trials.csv',vol),('peaks.csv.gz',fits),('events.csv.gz',events),('diagnostics.csv',power),('instrument.csv.gz',nuisance)]:
        if rows:write(out/k,rows)
    def summary(t):
        return {k:t[k]for k in ('tic','ticket','period','t0','sign','hours','joint_z','local_n','local_radius','local_drop','local_sap_z','bank_fail','local_fail','prior','other_harmonics','rotation_hint','clearance','stress_clearance','nuisance_z','nuisance_pass')}
    leading=[summary(next(t for t in fits if t['sign']==s and t['tic']==k))for s in (1,-1)for k in HOSTS if any(t['sign']==s and t['tic']==k for t in fits)]
    z=dict(allocation=code,skips=skip,calibration=calibration,control_direct=sum(t['direct']for t in positive_stats),control_blind=sum(t['blind']for t in positive_stats),
        tested=sum(t['examined']for t in vol),signed_grid=total,combined_grid=combined,retained=len(fits),bright=bright,leading=leading,
        promotions=[summary(t)for t in fits if t['promote']])
    jwrite(out/'summary.json',z);print('phase scoring',calibration,z['tested'],z['signed_grid'],len(z['promotions']),flush=True)
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Supply the registered SHA-256.')
    execute(sys.argv[1],Y/'discovery',Y/'screen')
