"""Empirical nulls and fixed-filter linear injection power. Retrospective."""
from temper_6936966 import HERE,KIC,tt,td,mad,np,pd,json
from scipy.stats import chi2
def analyze():
    loc=td.C/'eighth'
    forecast=json.loads((loc/'prospective.json').read_bytes())['targets']
    [trial]=[s for a in forecast if a['KIC']==KIC for s in a['trials']if s['sign']==1]
    event=pd.read_csv(HERE/'event.csv')
    null=pd.read_csv(HERE/'scan.csv')
    aliases=pd.read_csv(HERE/'aliases.csv')
    output=[]
    main=event[event.duration.gt(.9)&event.ingress.eq(.1)]
    for r in main.itertuples(index=False):
        t=null[(null.series==r.series)&(null.q==r.q)]
        z=t.z
        # Matched linear response conditional on fitted noise, masks and fixed times.
        power=trial['depth_ppm']/t.error
        output.append(dict(series=r.series,quarter=r.q,reserve=r.held,depth=r.depth,
            err=r.error,z=r.z,coverage=r.coverage,control_count=len(t),
            dim=(1+(z>=r.z).sum())/(1+len(t)),inverse=(1+(-z>=r.z).sum())/(1+len(t)),
            spread=mad(z),plus_3=(z+power>=3).mean(),minus_3=(-z+power>=3).mean(),
            plus_5p8=(z+power>=5.8).mean(),minus_5p8=(-z+power>=5.8).mean()))
    a=pd.DataFrame(output)
    a.to_csv(HERE/'empirical.csv',index=False,float_format='%.9g')
    out=[]
    for d,t in aliases[aliases.extra&aliases.coverage.gt(.7)].groupby('divisor'):
        w=t.error**-2
        z=(t.depth*w).sum()/np.sqrt(w.sum())
        out.append(dict(divisor=d,n=len(t),period=trial['period']/d,
                        depth=(t.depth*w).sum()/w.sum(),err=w.sum()**-.5,z=z))
    pd.DataFrame(out).to_csv(HERE/'extra.csv',index=False,float_format='%.9g')
    print(a[a.reserve].round(3).to_string(index=False))
    for s,u in main.groupby('series'):
        def meas(t):
            w=t.error**-2
            mu=(t.depth*w).sum()/w.sum()
            Q=((t.depth-mu)**2*w).sum()
            return round(mu,2),round(w.sum()**-.5,2),round(chi2.sf(Q,len(t)-1),4)
        print(s,meas(u),meas(u[u.q!=16]))
if __name__=='__main__':analyze()
