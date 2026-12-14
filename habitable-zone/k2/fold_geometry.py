"""Conditional transit-duration checks at the catalog radius and mass."""
from fold_stability import *


def summarize(v,r,draws,ess):
    _,p,d,g,h=draws.T
    ratio=np.sqrt(h*1.e-6)
    a_au=np.cbrt(r.mass*(p/365.25)**2)
    a=a_au/(r.r*.00465047)
    radius=ratio*r.r*109.076
    duration_c=p/np.pi*np.arcsin((1.+ratio)/a)
    coeff=d/duration_c
    ang=np.pi*d/p
    b2=((1.+ratio)**2-(a*np.sin(ang))**2)/np.cos(ang)**2
    grazing=(b2>(1.-ratio)**2)
    tau=np.arcsin(np.sqrt(np.maximum(0.,(1.-ratio)**2-b2)/(a*a-b2)))*p/np.pi
    implied=.5*(1.-tau/d)
    out=dict(epic=v['epic'],index=v['index'],sign=v['sign'],ess=ess,
             t=r.t,r=r.r,mass=r.mass,flux=np.median(r.lum/a_au**2),
             too_long=np.mean(b2<0),circular_grazing=np.mean(grazing),
             over_2p5=np.mean(radius>2.5),N=len(draws))
    for key,values in [('width_cadences',d/CAD),('ratio',coeff),('min_e',np.maximum(0.,(coeff**2-1)/(coeff**2+1))),
                       ('b',np.sqrt(b2[b2>=0.])),('implied_ingress',implied[b2>=0.]),('fitted_ingress',g)]:
        if len(values):
            for label,val in zip(('lo','median','hi'),np.quantile(values,[.16,.5,.84])):out[key+'_'+label]=val
    return out


def run():
    specs,inv=verify()
    groups=specs.reset_index()
    ref=pd.read_csv(OUT/'screen.csv')
    selected=groups[groups['index'].isin(ref.loc[ref.priority,'index'])]
    known=pd.read_csv(ROOT/'known_models.csv')
    results=[]
    for v in selected.to_dict('records'):
        e=v['epic']
        V=groups[groups.epic==e].to_dict('records')
        # Only FCOR at the nominated clock is needed for the shape check.
        raw=[]
        for c in (5,18):
            t,f,p,k,white=read(e,c,inv[e,c],known)
            keep=k&np.isfinite(f['FCOR'])
            u=t[keep];y=f['FCOR'][keep]*v['sign']
            d=v['d']
            for j in epochs(u,v['first'],v['p']):
                tc=v['first']+j*v['p']
                if sum(abs(u-tc)<max(.18,d*3))<13 or sum(abs(u-tc)<.75*d)<2:continue
                l=win(u,y,scale(u,y),tc,d,1,3.65)
                if not l:continue
                l.j=float(j);l.c=c;l.tc=tc
                raw.append(l)
        draws,ess=angles(v,raw)
        prior=pd.read_csv(OUT/'conditional.csv')
        assert abs(np.median(draws[:,4])-prior.loc[prior['index']==v['index'],'depth'].iloc[0])<1.e-5
        results.append(summarize(v,roster()[e],draws,ess))
    emit('geometry',results)
    print(pd.DataFrame(results).query('sign==1')[['epic','width_cadences_median','ratio_median','too_long','circular_grazing','b_median','implied_ingress_median','fitted_ingress_median','over_2p5']].round(3).to_string(index=False))


if __name__=='__main__':run()
