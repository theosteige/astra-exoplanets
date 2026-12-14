"""Discovery only. Recheck actual exposures for both signs, two TGLC channels,
two local baselines and shorter aliases. Scores are ranks, never probabilities.
"""
import sys,time,json,os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np,pandas as pd
import frontier_discovery as fd
import mixed_review as mr
from mixed_review import ms
from profile_events import measure
from harmonics import periodogram
D=fd.W/'review'
def load_rows(table,lo,hi):
    z=table[table.order.between(lo,hi)]
    files=[fd.R/f'{o}.csv.gz' for o in z.order]
    empty=','.join(str(p)for p in files if not p.exists())
    if empty:raise RuntimeError('need '+empty[:180])
    frames=[pd.read_csv(p)for p in files]
    s=pd.concat([a for a in frames if len(a)],ignore_index=True)
    t=s.merge(z.drop(columns='tic'),on=['order','source_id'],validate='m:1')
    assert len(s)==len(t)
    return t
def shortlist(t):
    a=t[(t.kind=='multi') & (t.sectors>=2)&t.dr.between(.37,1.335)&t.P.between(.815*t.prv,1.19*t.pem)&(t.rp<3.5)&(t.rp>.28)].copy()
    x=t.groupby(['order','sign']).score.max()
    a['opp']=x.reindex(pd.MultiIndex.from_arrays([a.order,-a.sign])).fillna(0).to_numpy()
    a['signed_prior']=a.score-.34*(a.opp.clip(6,11)-6)-.38*(a.minz<-2)-.5*(a.n2<3)-.49*(np.sqrt(a.chi)-1.4).clip(lower=0)-.85*(a.rp-2.62).clip(lower=0)
    a=a.sort_values('signed_prior',ascending=False)
    a['within']=a.groupby(['order','sign']).cumcount()
    return a[(a.within<5)&((a.score>=6.35)|((a.within<2)&(a.score>=5.84))|((a.rp<=2.0)&(a.within<2)&(a.score>=5.32))|(a.tier=='check'))]
def all_diagnostics(a,data):
    parts=mr.spec(data);raw=None
    rows=[]
    for r in a.itertuples(index=False):
        ev=mr.events(parts,r.P,r.T,r.D*1.10)
        res={}
        for k in 'pqs':
            sub=[v for v in ev if v['series']==k]
            m=measure(sub,k,r.sign)
            if not m:continue
            m['sectors']=len(set(v['sec'] for v in sub))
            z2=[];odd=[]
            for b in [0,1]:
                parity=measure([v for v in sub if v['cycle']%2==b],k,r.sign)
                if parity:odd.append((parity['depth'],parity['err']))
            m['parity_z']=(odd[0][0]-odd[1][0])/np.hypot(odd[0][1],odd[1][1]) if len(odd)==2 else np.nan
            for sec in set(v['sec']for v in sub):
                z2.append(measure([v for v in sub if v['sec']!=sec],k,r.sign).get('z',0.))
            m['other']=min(z2)
            res.update({k+'_'+s:v for s,v in m.items()})
        if min(res.get(k+'_z',0.) for k in 'ps')>3.35:
            if raw is None:raw=[(ms.prepare(*d,r.td/24.),periodogram(d[1],d[2]))for d in data if len(d[1])>150]
            res.update(mr.rivals(raw,r.P,r.T,r.D,r.sign))
        rows.append({**r._asdict(),**res})
    return rows
def rate(x):
    x=x.copy()
    for k in 'psq':
        for f in 'z n parity_z sectors other rms chi drop depth worst err peak'.split():
            col=k+'_'+f
            if col not in x:x[col]=0.
    for k in ['extra_z','amp','rot_n','extra_p','additional']:
        if k not in x:x[k]=0.
    x=x.fillna(0.)
    x['r_p']=109.076*x.rad*np.sqrt(np.maximum(0.,x.p_depth)*1e-6)
    x['r_s']=109.076*x.rad*np.sqrt(np.maximum(0.,x.s_depth)*1e-6)
    x['chan_delta']=abs(x.p_depth-x.s_depth)/np.maximum(1.,np.hypot(x.p_err,x.s_err))
    x['coh']=np.minimum(x.p_z,x.s_z)
    x['loso']=np.minimum(x.p_other,x.s_other)
    x['leading']=np.minimum(x.p_drop,x.s_drop)
    x['disp']=np.sqrt(np.maximum(x.p_chi,x.s_chi))
    x['r_cons']=(x.r_p+x.r_s)/2
    x['merit']=.26*x.z.clip(upper=12)+.33*x.coh.clip(upper=12)+.16*np.minimum(x.q_z,x.z)+.17*x.leading+.08*x.loso-.27*(x.opp.clip(6,12)-6)-.65*(x.disp-1.35).clip(lower=0)-.65*(x.chan_delta-1.1).clip(lower=0)-.42*(np.maximum(x.p_rms,x.s_rms)-1.35).clip(lower=0)-.65*(x.p_n<3)-1.5*(x.extra_z-3.45).clip(lower=0,upper=10)-.43*(np.maximum(abs(x.p_parity_z),abs(x.s_parity_z))-2.25).clip(lower=0)-.35*(np.maximum(x.p_peak,x.s_peak)>9)-.72*(x.r_cons-2.55).clip(lower=0)
    return x.sort_values('merit',ascending=False)
def data_for(g,vis):
    data,m=fd.load(int(g),vis[int(g)])
    for h,t,p,s,e in data:
        assert h['SECTOR']<=55 and int(h['GAIADR3'])==g and h['p']=='cal_aper_flux' and h['s']=='cal_psf_flux'
    return data
def bulk(lo,hi,n=1):
    stars,vis,_=fd.verify();start=time.monotonic()
    t=load_rows(stars,lo,hi)
    df=shortlist(t)
    print('rows',len(t),len(df),'directions',df.source_id.nunique(),'utc',fd.utc(),flush=True)
    D.mkdir(exist_ok=True);out=[]
    def one(arg):
        g,a=arg
        return all_diagnostics(a,data_for(g,vis))
    with ThreadPoolExecutor(n)as pool:
        for i,f in enumerate(pool.map(one,df.groupby('source_id',sort=False))):
            out.extend(f)
            if (i+1)%200==0:print('reviewed',i+1,len(out),round(time.monotonic()-start,2),flush=True)
    r=rate(pd.DataFrame(out))
    f=D/f'c_{lo}_{hi}.csv.gz'
    r.to_csv(f,index=False,compression={'method':'gzip','mtime':0})
    print('summary',len(r),fd.hashf(f),fd.utc(),flush=True)
    for sign in [1,-1]:
        h=r[(r.sign==sign)&(r.r_cons<3.25)].drop_duplicates('order').head(8)
        print(h[['order','tic','P','flux','r_cons','coh','p_z','s_z','q_z','leading','loso','extra_z','merit']].round(3).to_string(index=False))
if __name__=='__main__':bulk(*map(int,sys.argv[1:]))
