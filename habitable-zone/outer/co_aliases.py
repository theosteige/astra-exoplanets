"""Diagnose ζ Tuc's annual sidebands and phase coherence from discovery data only."""
from co_search import *
def fitcycle(s,base):
    # Project a fixed annual and the stable narrow rotation signal in this diagnostic fit.
    x=np.c_[base,signal(s.t,15.6544),signal(s.t,YR)]
    model=build(s,x)
    r=minimize_scalar(lambda p: -grid(model,[p]).gain[0],bounds=(850.,1080.),method='bounded')
    return x,float(r.x)
def diag(s,freq,predicted,names):
    basis=features(s);cyclex,period=fitcycle(s,basis)
    tests=[('published_only',937.,basis),('published_annual_rot',937.,cyclex),('fitted_cycle_annual_rot',period,cyclex),('alternate_cycle',1018.,cyclex)]
    out=[]
    for label,p,h in tests:
        a=build(s,h);cyc=point(a,p);yc=signal(s.t,p)@(cyc['A']*np.array([np.cos(cyc['phase']),np.sin(cyc['phase'])]))
        template=build(s,h,yc);after=build(s,np.c_[h,signal(s.t,p)])
        for k,P in enumerate(freq):
            direct=point(a,P);res=point(after,P)
            templ=grid(template,[P]);j=1 if k==0 else -1
            side=1./abs(1./p-j/YR)
            ray=abs(1./side-1./P)*np.ptp(s.t)
            vec=signal(s.t,P)@np.array([np.cos(predicted[k]),np.sin(predicted[k])])
            yes=signed(after,vec)
            delta=2.*np.log(len(s.t))+len(s.t)*np.log1p(-res['frac'])
            out.append(dict(pipe=s.pipe,model=label,target=names[k],cycle=p,cycle_amp=cyc['A'],sideband=side,rayleigh=ray,
                     P=P,template_A=templ.amp[0],template_phase=templ.phase[0],template_frac=templ.fraction[0],observed_A=direct['A'],observed_phase=direct['phase'],
                     after_A=res['A'],after_Z=res['raw_z'],after_fixed_p=res['p_fixed'],fixed_signed_Z=yes[2],delta_BIC=delta))
    return out
def run():
    rows=getdata();out=[]
    spots=[x for x in read(C/'peaks.csv')if x['label']=='c00'and x['rank']in ('2','3')]
    pts=[num(r['P'])for r in spots];orient=[num(r['phase'])for r in spots]
    for pipe in ('primary','DRS','native','lenient'):
        out+=diag(series(rows,'c00',pipe),pts,orient,['slow','fast'])
    write(C/'zeta_aliases.csv',out)
    for x in out:
        if x['pipe']=='primary':print(x['model'],x['target'],np.round([x[k]for k in 'cycle sideband rayleigh template_A observed_A after_A after_Z after_fixed_p delta_BIC'.split()],4))
if __name__=='__main__':run()
