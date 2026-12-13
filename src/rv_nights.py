"""Construct independent nightly RV inputs for transit/RV cross-checks.
Preselection and ranking only. Recheck native observations for every candidate.
A nightly integer is floor(BJD), which separates nights in Chile and Hawaii.
"""
from rv_targets import *
from functools import lru_cache
from scipy.linalg import qr
from scipy.special import xlogy
from scipy.optimize import minimize_scalar
from types import SimpleNamespace
ROOT=R/'rv_search';ROOT.mkdir(exist_ok=True)
def mad(a):
    a=np.array(a);a=a[np.isfinite(a)]
    return np.median(abs(a-np.median(a)))*1.482602 if len(a) else np.nan
@lru_cache(None)
def raw():
    h=pd.read_parquet(RV/'harps.parquet')
    h=h[(h.ins_mode=='HAM')&(h.drs_ccf_rvc.notna())&h.drs_bjd.notna()&h.drs_dvrms.between(.01,8.)&
        h.drs_ccf_noise.between(0.,.011)&h.drs_ccf_contrast.between(.01,99.)&h.drs_ccf_fwhm.between(1.,40.)&
        (h.drs_ccf_rvc.abs()<650.)].copy()
    # Split at the fiber change of late May 2015 and by mask. No velocity
    # transport between mismatched DRS masks. CCF noise in km/s, dvrms in m/s.
    h['ins']=np.where(h.drs_bjd<2457174.,'H03','H15')+'_'+h.drs_mask.fillna('other')
    h['err']=np.maximum(.2,np.maximum(h.drs_ccf_noise.abs()*1000.,h.drs_dvrms))
    h['v']=h.drs_ccf_rvc*1000.;h['fwhm']=h.drs_ccf_fwhm*1000.
    h['bis']=1000.*h.drs_bis_span.where(h.drs_bis_span.abs()<1.)
    h=h.rename(columns={'drs_bjd':'bjd','drs_berv':'berv','drs_ccf_contrast':'contrast','adp_dpid':'obs'})
    h['source']='harps';h['shk']=np.nan
    c=pd.read_parquet(RV/'cls6.parquet')
    c=c[c.e_RVel.between(.01,8.)&np.isfinite(c.RVel+c.BJD)].copy()
    c['source']='cls';c['shk']=c.SVal.where(c.SVal.between(.02,5.))
    c[['berv','fwhm','bis','contrast']]=np.nan
    c=c.rename(columns={'Inst':'ins','BJD':'bjd','RVel':'v','e_RVel':'err','ObID':'obs'})
    return h.groupby('main_id_simbad'),c.groupby('CPS')
def cohorts():
    return pd.read_csv(R/'rv_targets.csv',dtype={'cls_CPS':'str'}).set_index('tic')
FIELDS='source ins bjd obs v err berv fwhm bis contrast shk'.split()
def data(r):
    h,c=raw()
    s=[]
    if r.hn>0 and r.harps_name in h.groups:s.append(h.get_group(r.harps_name)[FIELDS])
    if r.cn>0 and r.cls_CPS in c.groups:s.append(c.get_group(r.cls_CPS)[FIELDS])
    if not s:return pd.DataFrame(columns=FIELDS)
    v=pd.concat(s,ignore_index=True)
    assert np.isfinite(v.bjd+v.v+v.err).all()
    return v.sort_values('bjd').reset_index(drop=True)
def nights(r):
    d=data(r)
    if len(d)==0:return d,d
    d['night']=np.floor(d.bjd).astype(int);d['t']=d.bjd-2457000.
    # Reject isolated gross failures in otherwise stable series. Preserve high
    # amplitudes and flag them downstream. All rejections are kept in native.
    d['ok']=False;d['bad']=''
    for name,b in d.groupby('ins'):
        bad=abs(b.v-b.v.median())>max(90.,12.*mad(b.v))
        d.loc[b.index[bad],'bad']='extreme'
        d.loc[b.index[~bad],'ok']=True
    t=d[d.ok].copy()
    t['w']=1./(t.err**2+np.where(t.source.eq('harps'),.4,.6)**2)
    cols='t v berv fwhm bis contrast shk'.split()
    a=t[cols].copy();key=['source','ins','night']
    wk=[t[k] for k in key]
    aux=(a.notna().mul(t.w,axis=0)).groupby(wk).sum()
    v=a.mul(t.w,axis=0).groupby(wk).sum()/aux
    v['n']=t.groupby(key).size()
    v['err']=1./np.sqrt(aux.v)
    v['rms']=t.groupby(key).v.std()
    v['span']=24.*(t.groupby(key).t.max()-t.groupby(key).t.min())
    # Large intra-night variability warns against giving high leverage to a
    # small group of anomalous points.
    v['err']=np.hypot(v.err,np.maximum(0.,v.rms.fillna(0.)**2/v.n-v.err**2)**.5)
    v=v.reset_index().sort_values('t')
    v['retain']=False
    for key,b in v.groupby('ins'):
        v.loc[b.index,'retain']=(len(b)>=4)&(b.err<13.)
    v=v.reset_index(drop=True)
    return d,v
def build():
    out=[];r=cohorts()
    aa=[];vv=[]
    for i,(tic,a)in enumerate(r.iterrows()):
        x,v=nights(a)
        if len(v):
            aa.append(x.assign(tic=tic));vv.append(v.assign(tic=tic))
            d=v[v.retain]
        else:d=v
        if len(d)>=6:
            y=d.v-d.groupby('ins').v.transform('median')
            out.append(dict(tic=tic,n=len(d),nraw=len(x),ngroup=d.ins.nunique(),years=(d.t.max()-d.t.min())/365.25,
                span=d.t.max()-d.t.min(),sig=mad(y),err=d.err.median(),hn=d.source.eq('harps').sum(),cn=d.source.eq('cls').sum(),bad=sum(~x.ok)))
        else:out.append(dict(tic=tic,n=len(d),nraw=len(x)))
        if i%100==0:print(i,flush=True)
    pd.concat(aa,ignore_index=True).to_parquet(ROOT/'rv_native.parquet',index=False)
    pd.concat(vv,ignore_index=True).to_parquet(ROOT/'rv_nights.parquet',index=False)
    q=pd.DataFrame(out)
    q.to_csv(ROOT/'coverage.csv',index=False)
    print(len(q),q.n.sum(),q.nraw.sum(),sum(q.n>=18),sum((q.n>=18)&(q.sig<20.)))
    print(q.describe().loc[['min','50%','max'],['n','nraw','years','sig','err','bad']].round(2))
if __name__=='__main__':build()
