"""Secondary, descriptive diagnostics on the already selected discovery trials.
No archive, cadence stream or target exposure is opened here."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from deep_catalog import F,R,sha
from deep_report import checkfile
from block19_catalog import emit
from search import CAD
from imaged_power import bkjd
S=F/'context'
PLAN=json.loads(Path('design/fill/model.json').read_bytes())
def main():
    checkfile('raw_sha256.json')
    v=pd.read_csv(F/'tests.csv.gz')
    inv=pd.read_csv(F/'inventory.csv')
    g=pd.read_csv(F/'events.csv.gz')
    e=g[g.stream.eq('protected')&g.group.ne('control')].copy()
    m=pd.read_csv(R/'audit'/'guarded.csv.gz').query('clear').set_index('epic')
    a=v[v.epic.isin(m.index)].copy()
    # The population consists of already selected times. Coincident centers
    # are a veto diagnostic only. Uniform offsets are a local reference.
    e=e.merge(a[['epic','sign','rank','duration']],on=['epic','sign','rank'],validate='many_to_one')
    channels=pd.read_csv('design/pdc_inputs.csv').rename(columns={'code':'campaign'})[['epic','campaign','channel']]
    e=e.merge(channels,on=['epic','campaign'],how='left',validate='many_to_one')
    events={k:d for k,d in e.groupby(['epic','sign','rank'])}
    fields={k:d.sort_values('tc')for k,d in e[e.z>=2.5].groupby('campaign')}
    rows=[];details=[]
    for q in a.itertuples():
        key=(q.epic,q.sign,q.rank);t=events.get(key)
        if t is None or not len(t):continue
        info=dict(epic=q.epic,group=q.group,sign=q.sign,rank=q.rank)
        sig=np.sqrt(t['info'].to_numpy())*max(0.,q.protected_depth)
        floor=max(.16*CAD,.028*q.duration)
        # This ignores covariance of overlapping windows and alias uncertainty.
        event_sigma=np.hypot(floor,np.sqrt(CAD*q.duration/2.)/np.maximum(sig,.15))
        times=t.tc.to_numpy()
        n=t.cycle.to_numpy()
        X=np.column_stack((np.ones(len(n)),n))
        I=X.T@(X/event_sigma[:,None]**2)
        epsilon=np.inf;period_err=np.inf;nfull=0
        if len(n)>=2 and np.ptp(n)>0:
            cov=np.linalg.inv(I)
            r=m.loc[q.epic]
            l,h=map(bkjd,PLAN['k2_calendar'][str(int(r.test))])
            future=np.arange(np.ceil((l+1.+.5*q.duration-q.epoch)/q.period),
                             np.floor((h-1.-.5*q.duration-q.epoch)/q.period)+1.)
            nfull=len(future)
            Xr=np.column_stack((np.ones(nfull),future))
            if nfull:epsilon=np.sqrt((Xr@cov*Xr).sum(axis=1)).max()
            period_err=np.sqrt(cov[1,1])
        for w in t.itertuples():
            # Inclusive, no exclusion of bright or faint time coincidences.
            if w.z<1.75:continue
            z=fields.get(w.campaign)
            if z is None:continue
            dt=max(CAD*.95,.28*q.duration)
            offsets=np.r_[0.,np.linspace(-.69,-.09,14),np.linspace(.09,.69,14)]
            centers=w.tc+offsets
            left=np.searchsorted(z.tc.values,centers-dt)
            right=np.searchsorted(z.tc.values,centers+dt)
            counts=[[],[]];other=[]
            for j,(lo,hi)in enumerate(zip(left,right)):
                u=z.iloc[lo:hi]
                f=u.epic.to_numpy()
                ok=f!=q.epic
                same=u.sign.to_numpy()==q.sign
                for k,subset in enumerate((ok&same,ok&~same)):counts[k].append(len(set(f[subset])))
                if j==0:
                    other=sorted(set(f[ok&same]))
                    same_channel=sorted(set(f[ok&same&(u.channel.to_numpy()==w.channel)]))
            p0,q0=np.asarray(counts[0]),np.asarray(counts[1])
            details.append(dict(**info,tc=w.tc,cycle=w.cycle,campaign=w.campaign,z=w.z,
              same=p0[0],opposite=q0[0],channel=w.channel,same_channel=len(same_channel),
              neighbor_ids=' '.join(map(str,other)),same_reference=np.mean(p0[1:]),opposite_reference=np.mean(q0[1:]),
              tie_fraction=np.mean(p0>=p0[0])))
        rows.append(dict(**info,period=q.period,epoch=q.epoch,duration=q.duration,rank_score=q.combined,screen=q.screen,
                test=m.loc[q.epic,'test'],depth=q.protected_depth,radius=q.R,flux=q.flux,nominal_full=nfull,
                projected_sigma_d=epsilon,period_error_d=period_err,n=len(t),steady_z=q.steady_z,
                good_flank=int((t.flank<6.).sum()),max_gap_suppressed=q.protected_z-q.steady_z,
                odd_max=q.odd_max,secondary=q.secondary_z,near_power=q.near_power,residue_median=q.residue_median))
    a0=pd.DataFrame(rows);b=pd.DataFrame(details)
    c=b.groupby(['epic','sign','rank']).agg(same_max=('same','max'),same_channel_max=('same_channel','max'),min_tie_fraction=('tie_fraction','min')).reset_index()
    merged=a0.merge(c,on=['epic','sign','rank'],how='left').sort_values('rank_score',ascending=False)
    emit(S/'ephemerides.csv.gz',merged);emit(S/'neighbors.csv.gz',b)
    print('Evaluated',len(a0),'tested ephemerides and',len(b),'events.')
    t=merged[merged.screen].drop_duplicates(['epic','sign'])
    print(t.groupby(['sign','nominal_full']).size().to_string())
    print(t[t.sign.eq(1)][['epic','period','rank_score','nominal_full','projected_sigma_d','steady_z','same_max','same_channel_max','near_power']].head(8).round(4).to_string(index=False))
if __name__=='__main__':main()
