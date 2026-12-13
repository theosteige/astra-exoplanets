"""Crossmatch HARPS-RVBank2 with our program, remeasure signals in SERVAL.

RVBank and ESO are alternative reductions of many of the same exposures.
Use as robustness checks only. Keep data beyond the end of RVBank out
of this branch. Compare each mapping against actual nightly times.
"""
from rv_prior import *
from rvbank2 import F
from scipy.spatial import cKDTree
import sys
BP=ROOT/'bank';BP.mkdir(exist_ok=True)
def match():
    s=add_positions(cohorts())
    d=pd.read_parquet(F/'table4.parquet')
    w=d.groupby('Target',as_index=False).agg(ra=('RAJ2000','median'),dec=('DEJ2000','median'),n=('BJD','size'))
    w=map_to(s,w,15.)
    j=pd.read_parquet(ROOT/'rv_native.parquet')
    o={k:c.bjd.values for k,c in j[j.source=='harps'].groupby('tic')}
    a={k:c.BJD.values for k,c in d.groupby('Target')}
    def near(t,y):
        if t not in o:return 0
        return np.sum(cKDTree(o[t][:,None]).query(a[y][:,None])[0]<.0012)
    w['matched']=[near(r.tic,r.Target) for r in w.itertuples()]
    w['retain']=(w.matched>=np.minimum(8.,w.n*.8)) & (w.matched>=3.)
    w.to_csv(ROOT/'bank_map.csv',index=False)
    t=d.merge(w[w.retain][['Target','tic']],on='Target')
    print('mapped',len(w),w.tic.nunique(),'retained',sum(w.retain),len(t),'spectra with match',w.matched.sum())
    return t
PROXIES=['CRX','dLW','Halpha','NaD1','NaD2','RHKp','BERV','NZPmlc','NZPdrs','ExpTime']
def nightly_bank(d,which='mlc'):
    key={'mlc':'DRVmlcnzp','drs':'RVdrsnzp','raw':'DRVmlc'}[which]
    d=d[(d.Flag==0)&d['e_'+key].between(.01,12.)&(d[key].abs()<650000.)].copy()
    d['ins']=np.where(d.BJD<2457174.,'H03','H15')+'_'+d.Target
    if which=='drs':d.ins=d.ins+'_'+d.Mask.fillna('none')
    d['v']=d[key];d['err']=d['e_'+key]
    d['t']=d.BJD-2457000.;d['night']=np.floor(d.BJD).astype(int)
    d['w']=1./(d.err**2+.35**2)
    d.loc[d.RHKp<=0.,'RHKp']=np.nan
    grp=['tic','ins','night']
    ix=[d[k]for k in grp];cols=['v','t']+PROXIES
    v=d[cols]
    aux=v.notna().mul(d.w,axis=0).groupby(ix).sum()
    z=v.mul(d.w,axis=0).groupby(ix).sum()/aux
    z['n']=d.groupby(grp).size()
    z['err']=np.sqrt(np.maximum(1./aux.v,d.groupby(grp).v.var().fillna(0.)/z.n))
    z=z.reset_index().sort_values(['tic','t'])
    # Scale for gross outliers from instrument medians only.
    ky=['tic','ins'];med=z.groupby(ky).v.transform('median')
    sc=1.482602*(z.v-med).abs().groupby([z.tic,z.ins]).transform('median')
    z=z[(z.err<=12.)&((z.v-med).abs()<np.maximum(12.*sc,90.))].copy()
    z=z[z.groupby(ky).t.transform('size')>=4].copy().reset_index(drop=True)
    z['shk']=z.RHKp;z['fwhm']=z.dLW;z['bis']=z.CRX;z['contrast']=z.Halpha;z['berv']=z.BERV
    z.to_parquet(ROOT/f'bank_{which}.parquet',index=False)
    print(which,len(d),len(z),z.tic.nunique(),z.groupby('tic').size().ge(18).sum())
    return z
@lru_cache(None)
def reductions(name):
    return nightly() if name=='original' else {k:v.reset_index(drop=True) for k,v in pd.read_parquet(ROOT/f'bank_{name}.parquet').groupby('tic')}
def star(tic,name,mode='trend'):
    act=mode=='act'
    return Star(tic,reductions(name)[tic],order=2 if act else 1,prior=2 if act else 1,activity=act)
def scanbank(name='mlc',mode='trend',subset=None):
    ticmeta=cohorts()
    start=time.monotonic()
    for i,(t,d) in enumerate(reductions(name).items()):
        dest=BP/f'{name}_{mode}_{t}.csv'
        if (subset is not None and t not in subset)or len(d)<18 or dest.exists():continue
        try:b=star(t,name,mode)
        except ValueError as e:
            if str(e)=='degrees':continue
            raise
        z=peaks(t,mode,star=b)
        if z is None:continue
        z['reduction']=name
        z.to_csv(dest,index=False)
        if i%35==0:print('bank',name,mode,i,round(time.monotonic()-start,2),flush=True)
def merged():
    meta=cohorts()
    pr={k:g for k,g in pd.read_csv(ROOT/'prior.csv').groupby('tic')}
    files=sorted(BP.glob('*.csv'))
    df=pd.concat([pd.read_csv(f)for f in files],ignore_index=True)
    q=pd.concat([tag(b,pr.get(t))for t,b in df.groupby('tic')],ignore_index=True)
    q['name']=q.tic.map(meta.harps_name)
    q['mass']=q.tic.map(meta.mass);q['msini']=q.minmass*q.mass**(2./3.)
    q['good']=(q.alias_gap*q.span>2.)&(q.old*q.span>2.)&(q.side*q.span>2.)&~q.p.between(.985,1.015)&~q.p.between(358.,375.)&(q.prior_dist>1.75)&(q.side_dist>1.75)&(q.dof>=20)&(q.span/q.p>2.4)
    q=q.merge(pd.read_csv(ROOT/'later_count.csv'),on='tic',how='left')
    q.to_parquet(ROOT/'signals_bank.parquet',index=False)
    return q
def compare(d,activity=True):
    out=[]
    for t,g in d.groupby('tic'):
        g=g.copy()
        detail={}
        for r in ['original','mlc','drs']:
            if t not in reductions(r):continue
            for mode in ['trend','act']:
                try:b=star(t,r,mode)
                except ValueError:continue
                z=b.betas(g.p.values,ep=np.zeros(len(g)))
                prefix=r[:1]+mode[:1]+'_'
                for k in ['ll','freeK','angle','ks','kc','ks_err','kc_err']:
                    detail[prefix+k]=z[k].values
        if activity and t in reductions('mlc'):
            h=reductions('mlc')[t]
            for k in PROXIES:
                s=h[h[k].notna()].copy()
                s=s[s.groupby('ins').t.transform('size')>=5].copy()
                if len(s)<16 or mad(s[k])<=0:continue
                s.v=(s[k]-s[k].median())/mad(s[k]);s.err=1.
                try:b=Star(t,s,order=1,prior=0)
                except ValueError:continue
                detail['ind_'+k]=b.betas(g.p.values).ll.values
        out.append(pd.concat([g,pd.DataFrame(detail,index=g.index)],axis=1))
    a=pd.concat(out,ignore_index=True)
    if activity:a['proxy_peak']=a[[k for k in a if k.startswith('ind_')]].max(axis=1)
    for left,right in [('ot','mt'),('oa','ma'),('mt','dt'),('mt','ma'),('ot','oa')]:
        a[left+right+'_delta']=((a[left+'_angle']-a[right+'_angle']+.5)%1.)-.5
    return a
def all_points():
    a=pd.read_parquet(ROOT/'signals.parquet');a['reduction']='original'
    b=merged()
    q=pd.concat([a,b],ignore_index=True)
    d=compare(q)
    d.to_parquet(ROOT/'rechecks.parquet',index=False)
    return d
if __name__=='__main__':
    for task in sys.argv[1:]:
        if task=='prepare':
            d=match()
            for which in ['mlc','drs','raw']:nightly_bank(d,which)
        elif task=='collect':all_points()
        else:scanbank(*task.split(':'))

