"""Exploration of an exposed sector boundary after the registered null result.
No additional archive is read. The original eligibility flag is never altered.
"""
from mt_hold import *
from me_filter import setup,spread
def comparison(t,f,tc,h):
    # Match the locked 34-cadence center and the one retained baseline. Evaluate
    # both time orientations throughout the sector to expose edge sensitivity.
    b=setup(t,f,f);k=int(round((tc-b.ref)*720.))
    w=h/24.;n0=int(round(30.*h))
    ct=b.cc;x=t-b.ref;sumy=b.p.sy
    def avg(lo,hi):
        i=np.searchsorted(x,ct+lo*w);j=np.searchsorted(x,ct+hi*w)
        n=j-i
        return n,(sumy[j]-sumy[i])/np.maximum(1,n)
    ins,y=avg(-.5,.5);row=[]
    for label,lo,hi in [('earlier',-2.,-1.),('farther',-3.,-2.),('nearer',-1.60,-.60),('later',1.,2.)]:
        n,a=avg(lo,hi);good=(ins>=.70*n0)&(n>=.60*n0)
        d=a-y;outside=good&(abs((ct+b.ref)-tc)>4*w)
        local=d[outside];sc=spread(local)
        valid=bool(good[k]);estimate=float(d[k])if valid else None
        empirical=(1+sum(local>=estimate))/(1+len(local))if valid else None
        # Separate trailing endpoints. They must be preceded by enough clean
        # points for the two earlier windows but have no usable later flank.
        nr,_=avg(1.,2.);edges=outside&(nr<.60*n0)
        row.append(dict(side=label,n_in=int(ins[k]),n_off=int(n[k]),eligible=int(valid),contrast_ppm=estimate,scale_ppm=sc,z=estimate/sc if valid else None,empirical=empirical,all_centers=len(local),edge_centers=int(sum(edges)),edge_prevalence=float(np.mean(d[edges]>=estimate))if valid and np.any(edges)else None))
    return row
def run():
    forecast=next(r for r in readcsv(MT/'forecast.csv')if r['which']=='MS00890')
    outcome=next(r for r in readcsv(TEST/'outcomes.csv')if r['which']=='MS00890')
    assert outcome['status']=='insufficient'and outcome['n']=='0'
    visits=[v for v in readcsv(TEST/'events.csv.gz')if v['which']=='MS00890'and v['phase']=='0.0']
    source=next(r for r in readcsv(MT/'planned.csv')if r['tic']==forecast['tic'])
    meta,(t,f,s)=stored(source)
    gaps=[];rows=[]
    for v in visits:
        tc=float(v['BJD_TDB']);h=float(v['hours'])
        k=np.searchsorted(t,tc);assert 0<k<len(t)
        gaps.append(dict(bjd=tc,nearest_before=float(t[k-1]),nearest_after=float(t[k]),first=float(t[0]),last=float(t[-1]),n_inside=int(v['n']),n_accepted=int(float(v['p_w'])>0.)))
        if int(v['n'])==0:continue
        for label,fl in [('PDC',f),('SAP',s)]:
            for q in comparison(t,fl,tc,h):rows.append(dict(tic=forecast['tic'],sector=source['sector'],bjd=tc,reduction=label,**q))
    dump('posthoc/gaps.csv',gaps);dump('posthoc/one_sided.csv',rows)
    for r in rows:
        print(r['reduction'],r['side'],r['n_in'],r['n_off'],*[round(r[k],4)if r[k]is not None else None for k in ['contrast_ppm','scale_ppm','z','empirical','edge_prevalence']],r['edge_centers'])
if __name__=='__main__':run()
