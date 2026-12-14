"""Offline timing-only access checks, synthetic window and twin-track rehearsal."""
from nd_window import *
from nd_example import sample_sign,TRUTH
def rehearsal():
    samples=sample_sign(1)
    summary=pressure(scan(samples,31),samples,31)
    if len(summary['window_screen'])!=2 or any(s['pass_all']for s in summary['window_screen']+summary['screen']):raise ValueError('trial calibration')
    rows=[];coverage=[]
    for k in STARS:
        g=grid(k,problem(samples,k));h=grid(k,problem(samples,k,'red'))
        # Synthetic jitter is illustrative. Use equal errors and nuisance-only projections for the planning clock map.
        for limb in g.ls:
            limb.W=np.eye(limb.n);limb.q=ortho(nuisance(limb.s,'base'))
        full=[z for z in read(PLAN/'band.csv.gz')if z['star']==k and num(z['mass'])==3.]
        for x in full:
            a=aliases(k,g,dict(P=num(x['P']),M=3.));src=alt_periods(a)
            strict=int(not any(v['block']for v in a))
            if bool(strict)!=bool(not x['tags']):raise ValueError('inconsistent veto')
            stats=measure(k,g,num(x['P']),src)
            extra=int(len(stats)>0 and all(v['clear']for v in stats))
            coverage.append(dict(star=k,p=x['P'],strict=strict,internal=len(src),new=extra))
        h=grid(k,problem(samples,k));top=peaks(h)[0]
        a=aliases(k,h,top);src=alt_periods(a)
        for v in measure(k,h,top['P'],src):rows.append(v)
    print('Simulated window',summary['window_screen'],flush=True)
    return coverage,rows
if __name__=='__main__':
    a,b=rehearsal()
    for s in STARS:print(s,[sum(bool(x[k])for x in a if x['star']==s)for k in ['strict','internal','new']])
    print(b);save('rehearsal.csv',b);save('window_coverage.csv.gz',a)
