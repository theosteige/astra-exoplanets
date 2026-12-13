"""Unchanged LEO metrics on residual flux after subtracting catalog models.
Use all nominal cadences even during overlaps, controlled by fits excluding
the proposed transit. Keep blind and protected flattening and all failures.
"""
from tic425_phot import *
def star(t):
    assert t==T
    return SimpleNamespace(R=.729818,M=.77,em=.087843,er=.05207,teff=4792.,u=.417,v=.238,secs=SECS,full=[13])
def cand(t):return body(0)
def others_k(t):return models()[1:]
U=HOME
from leo_vetter.main import TCELightCurve
from leo_vetter.thresholds import check_thresholds
from prepare import mad,flatten
import io,contextlib,traceback
SUB=U/'leo_residual';SUB.mkdir(exist_ok=True)
def residual(t,s,mode='pdc'):
    v=lc(t,s,mode)
    y=v.y.copy()
    for m in others_k(t):
        g=template(m,delta(v.t,m.period,m.epoch),v.dt)
        y/=1.-g*m.depth*1e-6*v.fac
    return v,y
def prepare_sample(t,s,cfg,nb):
    h=star(t);m=cand(t)
    v,y=residual(t,s,'sap'if 'sap'in cfg else'pdc')
    protect=(abs(delta(v.t,m.period,m.epoch))<.825*m.days)if 'blind'not in cfg else np.zeros(len(y),bool)
    width=2. if 'wide'in cfg else 15.*.0756*h.R/h.M**(1./3.)
    if s in h.full:
        f=y-1.
        q=v.ok
        n=1
    else:
        f,q=flatten(v.t,y,v.ok,width,protect);n=nb
    i=np.flatnonzero(q);group=i//n
    count=np.bincount(group)
    ok=count>=max(1,n//2)
    ns=count[ok]
    tot=lambda z:np.bincount(group,weights=z[i])[ok]
    time=tot(v.t)/ns;raw=tot(y)/ns/np.median(y[q])
    flux=tot(f)/ns/v.fac
    err=tot(((1.+f)*v.e/v.y)**2)**.5/ns/v.fac
    if 'blind'in cfg or s in h.full:
        md=mad(flux);flux=np.clip(flux,-9.*md,9.*md);err=md*np.sqrt(n/ns)
    return np.column_stack([time,raw,1.+flux-np.average(flux,weights=ns),err,np.full_like(time,s)])
def runleo(t,cfg,nb,sc):
    h=star(t);m=cand(t);p=m.period*sc;e=m.epoch;d=m.days
    st=dict(mass=h.M,rad=h.R,e_mass=h.em,e_rad=h.er,rho=h.M/h.R**3,Teff=h.teff,e_Teff=150.,u1=h.u,u2=h.v)
    name=f'{t}_{sc:g}_{cfg}_{nb}'
    path=SUB/(name+'.csv')
    if path.exists():return
    v=h.secs+(h.full if 'extra'in cfg else[])
    a=np.vstack([prepare_sample(t,s,cfg,nb)for s in sorted(v)])
    x,r,y,err,sec=a.T
    assert np.isfinite(a).all()and np.min(np.diff(x))>0
    tl=TCELightCurve(t,x,r,y,err,p,e,d,planetno=3)
    tl.compute_flux_metrics(st,verbose=False)
    fa=io.StringIO();fp=io.StringIO()
    with contextlib.redirect_stdout(fa):f1=check_thresholds(tl.metrics,'FA',verbose=True)
    with contextlib.redirect_stdout(fp):f2=check_thresholds(tl.metrics,'FP',verbose=True)
    rec=dict(run=name,scale=sc,mode=cfg,nb=nb,FA=int(f1),FP=int(f2),
            fa_details=' | '.join(fa.getvalue().strip().splitlines()),fp_details=' | '.join(fp.getvalue().strip().splitlines()),**tl.metrics)
    pd.DataFrame([rec]).to_csv(path,index=False)
    pd.DataFrame(dict(run=name,cycle=tl.tran_epochs,SES=tl.SES,rubble=tl.rubble,chases=tl.chases,redchi=tl.redchi2)).to_csv(SUB/(name+'_cycles.csv'),index=False)
    print(name,'MES',round(rec['MES'],2),'valid',rec['new_N_transit'],rec['N_transit'],'FA',rec['fa_details'][:120],'FP',rec['fp_details'][:100],flush=True)
def run(ts):
    for cfg,nb in [('blind',6),('masked',6),('wide',6),('masked',3),('masked',9),('sap',6),('masked_extra',6),('blind_extra',6),('masked_extra',3),('wide_extra',6)]:
        for t in ts:
            if 'extra'in cfg and not star(t).full:continue
            for sc in ([1.,.5,2.] if cfg=="masked" and nb==6 else [1.]):
                try:runleo(t,cfg,nb,sc)
                except Exception as ex:print('failed',t,cfg,nb,sc,str(ex)[:110]);traceback.print_exc(limit=3)
    f=sorted(p for p in SUB.glob('*.csv')if '_cycles'not in p.name)
    if f:pd.concat([pd.read_csv(v)for v in f],ignore_index=True).to_csv(U/'leo_residual.csv',index=False)
if __name__=='__main__':run(list(map(int,sys.argv[1:]))or [T])

