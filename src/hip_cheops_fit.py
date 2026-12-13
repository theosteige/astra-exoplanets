"""Time the two known transits covered by CHEOPS. No 40.75 d transit was observed.
The two pipeline versions are alternate reductions, not additional visits.
"""
from hip_phot import *
from hip_other import P
from hip_check_controls import compare
from scipy.stats import median_abs_deviation
@lru_cache(None)
def readcurve(ap='default'):
    return pd.read_csv(P/('cheops_'+ap+'.csv.gz'))
@lru_cache(None)
def linear(label):
    a=pd.read_csv(OUT/'first_native_fits.csv')
    v=a[(a.label==label)&(a.field=='PDCSAP_FLUX')&(a.extra==int(label=='long'))].iloc[0]
    return v.epoch,v.period
def visit_info():
    q=readcurve();rows=[]
    for key,d in q.groupby('file_key'):
        t=d.obj_date_bjd_vect.values-57000.
        for label in EPH:
            e,p=linear(label)
            n=round((t.mean()-e)/p);T=e+n*p
            di=EPH[label][2]*.5
            dist=min(abs(t-T))
            rows.append(dict(file=key,label=label,nobs=len(t),nq0=(d.photom_event_vect==0).sum(),start=t.min(),end=t.max(),cycle=n,tc=T,dist=dist,covered=(np.abs(t-T)<=di).sum()))
    a=pd.DataFrame(rows)
    a.to_csv(OUT/'cheops_opportunities.csv',index=False)
    return a
def cv(g,default=1.):
    return (g-np.nanmedian(g))/max(np.nanstd(g),1.e-10)
def cheops(label='b',version='V0300',ap='default',order=2,aux=True,quad=False,raw=False):
    assert label in ('b','c')
    code=dict(b='CH_PR100031_TG045001_',c='CH_PR110048_TG032101_')[label]+version
    a=readcurve(ap);a=a[(a.file_key==code)&(a.photom_event_vect==0)].drop_duplicates('obj_date_bjd_vect').sort_values('obj_date_bjd_vect')
    t=a.obj_date_bjd_vect.values-57000.
    field='photom_flux_raw_vect' if raw else 'photom_flux_vect'
    f=a[field].values;m=np.nanmedian(f)
    y=(f/m-1.)*1e6;err=a[field+'_err'].values/m*1e6
    e,p=linear(label);n=round((t.mean()-e)/p);tc=e+p*n
    x=t-tc
    cols=[np.ones_like(t),cv(x)]
    if quad:cols.append(cv(x)**2)
    roll=np.deg2rad(a.photom_roll_angle_vect.values)
    for j in range(1,1+order):cols.extend([np.sin(j*roll),np.cos(j*roll)])
    if aux:
        for k in ['photom_centroid_x_vect','photom_centroid_y_vect','photom_background_vect','photom_conta_lc_vect','image_metadata_therm_aft_1']:
            q=a[k].values
            if np.isfinite(q).all() and np.std(q)>1.e-8:cols.append(cv(q))
    X=np.column_stack(cols)
    good=np.isfinite(t+y+err)&np.all(np.isfinite(X),axis=1)&(err>0)&(abs(y)<max(4000.,8*mad(y)))
    # A priori clipping scale is many times the known depths.
    for _ in range(2):
        A=X[good];w=np.linalg.lstsq(A,y[good],rcond=None)[0]
        re=y-X@w
        good&=abs(re-np.median(re[good]))<max(7*mad(re[good]),2400.)
    assert good.sum()>.65*len(t)
    return Segment(0,n,tc,t[good],y[good],err[good],X[good],np.zeros(good.sum()),np.arange(good.sum()),f[good],code,label)
def evaluate(s):
    # Approximate band-specific LD. Timing robustness is checked across baselines.
    e,p=linear(s.label);k,b,d=dict(b=(.024,.66,3.15),c=(.024,.36,4.75))[s.label]
    d=d/24.
    def calc(v,all=False):
        dt,kk,du=v
        tr=transit(s.x-dt,p,kk,b,du,.43,.22,exp=1./1440,n=3)
        if all:return tr
        return s.project(s.y-tr)/s.err
    center=min(np.arange(-.05,.0501,.003),key=lambda x:np.sum(calc([x,k,d])**2))
    z=least_squares(calc,[center,k,d],x_scale='jac',bounds=([-.065,.005,.65*d],[.065,.05,1.4*d]),max_nfev=200)
    J=z.jac;v=np.linalg.pinv(J.T@J)
    w=v@J.T
    blocks=np.floor((s.t-s.t[0])*96.).astype(int)
    C=np.zeros((blocks.max()+1,3));np.add.at(C,blocks,(w*z.fun).T)
    sig=np.sqrt(np.maximum(np.diag(v),np.diag(C.T@C)))
    dt,kk,du=z.x
    m=calc(z.x,True)
    ev=dict(label=s.label,cycle=s.cycle,n=s.n,t0=s.ref+dt,dt=dt*1440,err=sig[0]*1440,k=kk,dk=sig[1],durh=du*24.,ddurh=sig[2]*24.,dchi=np.sum((s.project(s.y)/s.err)**2)-2.*z.cost,red=2*z.cost/(len(s.y)-3-s.X.shape[1]))
    return ev,pd.DataFrame(dict(t=s.t,dt=s.t-s.ref,flux=s.y,e=s.err,local=s.local(m),model=m))
def main():
    h=visit_info()
    print(h[h.file.str.endswith('300')&h.label.isin(['long','b','c'])].query("label=='long' or covered>0")[['file','label','start','end','tc','dist','covered']].round(4).to_string(index=False))
    out=[]
    for lab in ['b','c']:
        for version in ['V0300','V0200']:
            for order,aux,quad,raw in [(2,True,False,False),(1,True,False,False),(3,True,False,False),(2,False,False,False),(2,True,True,False),(2,True,False,True),(0,False,False,False)]:
                s=cheops(lab,version,order=order,aux=aux,quad=quad,raw=raw)
                ev,series=evaluate(s);out.append(dict(ver=version,order=order,aux=aux,quad=quad,raw=raw,**ev))
                if order==2 and aux and not quad and not raw:series.to_csv(OUT/f'cheops_{lab}_{version}.csv',index=False)
    q=pd.DataFrame(out);q.to_csv(OUT/'cheops_fits.csv',index=False)
    print(q[q.ver=='V0300'].drop(columns=['ver','cycle','dk','ddurh']).round(4).to_string(index=False))
if __name__=='__main__':main()
