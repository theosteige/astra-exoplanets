"""Crossmatch our targets to published, claimed and previously detected RV signals.
The Sciscape deposit contains an archived Fraser survey as well as its own
signals and extra literature. Include even rejected hits for priority review.
"""
from open_prior import lit,scibundle,eucatalog
from rv_holdout import unit
from rv_screen import *
import io
from scipy.spatial import cKDTree
def bank(name):
    z=scibundle()
    loc=next(s for s in z.namelist()if s.endswith('/'+name+'.csv'))
    return pd.read_csv(io.BytesIO(z.read(loc)))
def map_to(s,h,cut=9.):
    valid=np.isfinite(h.ra+h.dec)
    h=h[valid].copy().reset_index(drop=True)
    t=cKDTree(unit(s.ra00,s.de00))
    a,b=t.query(unit(h.ra,h.dec))
    c,e=cKDTree(unit(s.ra16,s.dec16)).query(unit(h.ra,h.dec))
    ids=np.where(a<c,b,e)
    h['sep']=np.minimum(a,c)*206264.806
    h['tic']=s.index.values[ids]
    return h[h.sep<cut].copy()
def add_positions(z):
    return z.assign(ra00=(z.ra16-16.*z.pmra/(3.6e6*np.cos(np.deg2rad(z.dec16))))%360.,de00=z.dec16-16.*z.pmdec/(3.6e6))
def prepare():
    s=add_positions(cohorts())
    h=map_to(s,eucatalog(),13.)
    h.to_csv(ROOT/'exoplanet_eu.csv',index=False)
    r=map_to(s,bank('rvbank_gls_survey_all_stars'))
    r.to_csv(ROOT/'fraser_stars.csv',index=False)
    d=lit();cross=r.set_index('target').tic.to_dict()
    d['tic']=d.target.map(cross).fillna(d.tic).astype('int64')
    d=d[d.tic.isin(s.index)]
    kp=['tic','target','P','P_det','K','class','lit_match','lit_note','lit_status','hard_flags','soft_flags','final_list','tier']
    d[kp].to_csv(ROOT/'scape_peaks.csv',index=False)
    v=bank('rvbank_vetting_results')
    records=[]
    def row(tic,src,name,p,classif):
        if np.isfinite(p)and p>0. and tic in s.index:records.append(dict(tic=tic,source=src,id=name,P=p,status=classif))
    for tic in s.index:
        for p in previous(tic):row(tic,'NASA','',p,'catalog')
    for a in h.itertuples():row(a.tic,'eu',a.name,a.orbital_period,a.planet_status)
    for a in r.itertuples():
        for i in range(1,4):
            row(a.tic,'Fraser',a.target,getattr(a,'P'+str(i)),'vetted'if ((v.target==a.target)&(v.peak==i)).any()else 'raw')
    for a in d.itertuples():
        row(a.tic,'scape',a.target,a.P,a.final_list)
        if abs(a.P_det-a.P)>.0001:row(a.tic,'scape_det',a.target,a.P_det,a.final_list)
    q=pd.DataFrame(records)
    q.to_csv(ROOT/'prior.csv',index=False)
    print('field stars',len(s),'eu',len(h),h.tic.nunique(),'sciscape',len(d),d.tic.nunique(),'fraser',len(r))
    return q
def tag(v,h):
    k=v.copy()
    f=1./k.p.values;span=k.span.values
    if h is None or not len(h):
        k['prior_dist']=np.inf;k['side_dist']=np.inf
        k['prior_period']=np.nan;k['prior_name']='';k['prior_status']=''
        return k
    p=h.P.values
    # Fraction of one Fourier resolution element. Check period and daily
    # or annual aliases. The difference between wavelengths is still reviewed.
    d=abs(f[:,None]-1./p)*span[:,None]
    i=d.argmin(1);k['prior_dist']=d.min(1)
    k['prior_period']=p[i];k['prior_name']=h.source.values[i];k['prior_status']=h.status.values[i]
    at=np.r_[1.,1.0027379,2.0054758,1./365.256,2./365.256]
    cand=np.r_[2./p,.5/p,3./p,1./(3.*p),abs(1./p[:,None]+np.r_[at,-at]).ravel()]
    k['side_dist']=np.min(abs(f[:,None]-cand),axis=1)*span
    return k
def collect():
    pr={k:g for k,g in pd.read_csv(ROOT/'prior.csv').groupby('tic')}
    s=cohorts();s['name']=np.where(s.hn>0,s.harps_name,s.cls_name)
    meta=s[['name','new','mass','rad','cn','hn','ntce','tmag']]
    paths=sorted(DIRECT.glob('*.csv'))
    df=pd.concat([pd.read_csv(p) for p in paths],ignore_index=True)
    q=pd.concat([tag(b,pr.get(t))for t,b in df.groupby('tic')],ignore_index=True).merge(meta,on='tic')
    q['msini']=q.minmass*q.mass**(2./3)
    q['daily']=q.p.between(.985,1.015)
    q['sparse']=(q.dof<20)|(q.span/q.p<2.4)
    q['nprev']=q.tic.map({k:len(v)for k,v in pr.items()}).fillna(0).astype(int)
    q['good']=(q.alias_gap*q.span>2.)&(q.old*q.span>2.)&(q.side*q.span>2.)&~q.daily&~q.p.between(358.,375.)&(q.prior_dist>1.75)&(q.side_dist>1.75)&~q['sparse']
    h=ROOT/'later_count.csv'
    if h.exists():q=q.merge(pd.read_csv(h),on='tic',how='left')
    q.to_parquet(ROOT/'signals.parquet',index=False)
    return q
def show(q,n=15):
    print(q.sort_values('ll',ascending=False).drop_duplicates('tic')[[k for k in ['tic','name','n','mode','p','ll','freeK','msini','prior_dist','side_dist','prior_period','prior_status','HARPS','ESPRESSO']if k in q]].head(n).round(3).to_string(index=False))
if __name__=='__main__':
    prepare();z=collect()
    show(z[z.good&(z.freeK<55.)],18)
