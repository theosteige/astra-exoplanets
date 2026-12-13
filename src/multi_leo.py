"""Use LEO-Vetter 1.2.0 on SPOC two-minute data, including sensitivity tests.

One pass leaves the candidate unprotected while flattening. Another masks
all candidate events. The original sector gaps are retained in all tests.
"""
from multi_fit import *
from leo_vetter.main import TCELightCurve
from leo_vetter.thresholds import check_thresholds
import io,contextlib,traceback
LEO=U/'leo';LEO.mkdir(exist_ok=True)
def pars(t,scale=1.):
    a=readdraw(t)
    e=float(a.epoch.median());p=float(a.period.median())*scale
    d=float(a.hours.median())/24.
    return e,p,d
def sample(t,s,epoch,p,d,config='blind',nb=6):
    h=star(t);v=lc(t,s,'pdc')
    known=block(t,v.t,fac=1.65)
    protect=known.copy()
    if config in ['mask','wide']:protect|=abs(delta(v.t,p,epoch))<.825*d
    width=15.*.0756*h.R/h.M**(1./3.)
    if config=='wide':width=2.
    y,q=flatten(v.t,v.y,v.ok,width,protect)
    q&=~known
    i=np.flatnonzero(q);group=i//nb
    count=np.bincount(group)
    ok=count>=max(1,nb//2)
    n=count[ok]
    tot=lambda z:np.bincount(group,weights=z[i])[ok]
    time=tot(v.t)/n;raw=tot(v.y)/n/np.median(v.y[q])
    flux=tot(y)/n
    err=tot(((1.+y)*v.e/v.y)**2)**.5/n
    if config=='blind':
        m=mad(flux);flux=np.clip(flux,-9.*m,9.*m);err=m*np.sqrt(nb/n)
    return np.column_stack([time,raw,1.+flux-np.average(flux,weights=n),err,np.full_like(time,s)])
def leo(t,scale=1.,config='blind',nb=6):
    h=star(t)
    e,p,d=pars(t,scale)
    st=dict(mass=h.M,rad=h.R,e_mass=h.em,e_rad=h.er,rho=h.M/h.R**3,Teff=h.teff,e_Teff=150.,u1=h.u,u2=h.v)
    name=f'{t}_{scale:g}_{config}_{nb}'
    a=np.vstack([sample(t,s,e,p,d,config,nb)for s in sorted(h.secs)])
    x,r,y,err,sec=a.T
    assert np.isfinite(a).all()and np.min(np.diff(x))>0
    tl=TCELightCurve(t,x,r,y,err,p,e,d,planetno=4 if t==J else 2)
    tl.compute_flux_metrics(st,verbose=False)
    fa=io.StringIO();fp=io.StringIO()
    with contextlib.redirect_stdout(fa):f1=check_thresholds(tl.metrics,'FA',verbose=True)
    with contextlib.redirect_stdout(fp):f2=check_thresholds(tl.metrics,'FP',verbose=True)
    rec=dict(run=name,scale=scale,mode=config,nb=nb,FA=int(f1),FP=int(f2),
            fa_details=' | '.join(fa.getvalue().strip().splitlines()),fp_details=' | '.join(fp.getvalue().strip().splitlines()),**tl.metrics)
    pd.DataFrame([rec]).to_csv(LEO/(name+'.csv'),index=False)
    pd.DataFrame(dict(run=name,cycle=tl.tran_epochs,SES=tl.SES,rubble=tl.rubble,chases=tl.chases,redchi=tl.redchi2)).to_csv(LEO/(name+'_cycles.csv'),index=False)
    print(name,'MES',round(rec['MES'],2),'valid',rec['new_N_transit'],rec['N_transit'],'FA',rec['fa_details'][:170],'FP',rec['fp_details'][:150],flush=True)
def run(ts,tests):
    for test in tests:
        for t in ts:
            for sc in ([1.,1.5,3.]if t==A else[1.]):
                try:leo(t,sc,*test)
                except Exception as ex:print('failed',t,test,sc,str(ex)[:110]);traceback.print_exc(limit=2)
    f=sorted(p for p in LEO.glob('*.csv')if '_cycles'not in p.name)
    if f:pd.concat([pd.read_csv(v)for v in f],ignore_index=True).to_csv(U/'leo.csv',index=False)
if __name__=='__main__':run(list(map(int,sys.argv[1:]))or[A,B,J,G],[('blind',6),('mask',6),('wide',6),('mask',3),('mask',9)])

