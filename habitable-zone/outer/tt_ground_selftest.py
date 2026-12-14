"""Validate synthetic recovery and anti-false-positive cases before unlock."""
from tt_ground_score import *
def fixture(family,sign=1):
    rng=np.random.default_rng(1452829);blocks=[]
    for i,numbers in [('TT001',[12,81]),('TT064',[8,21,100,214]),('TT088',[-43,-19,-18,-14,31])]:
        pars,groups=clocks();p=pars[i];k=family if i=='TT088'else p['primary'];s=p['models'][p['primary']]
        for n in numbers:
            x=np.arange(-275.,276.,2.);t=p['t0']+n*p['period']+x/1440.
            y=rng.normal(0.,450.,len(x))+x*.47-sign*s['depth_ppm']*make(x,groups[i,n][k][0],s['fwhm_min'],s['ingress_min'])
            r=dict(id=i,site='synthetic',filter='r',fid=str(n+1000))
            meta=dict(unambiguous=1,raw_table=1)
            b=stage(r,t,y,meta);blocks.append(b)
    return blocks
def run():
    selfcheck()
    for f,sign in [('sin0',1),('line',1),('catalog',1),('sin0',-1)]:
        blocks=fixture(f,sign);table,epochs,summary,draws,arrays,d=summarize(blocks,127 if sign==-1 else 255)
        q=next(r for r in summary if r['id']=='TT088'and r['variant']=='regular')
        print(f,sign,'gain',round(q['delta'],2),'events',q['transits'],'controls',d['controls'],'tails',[round(r['tail'],4)for r in draws if r['id']=='TT088'and r['case']<2],flush=True)
        if f=='sin0'and sign==1:assert d['events']and d['controls']and d['stress']and d['strong'] and d['loo']
        elif sign==1:assert q['delta']<0.
        else:assert not d['events']and not d['controls']
    print('signed synthetic checks passed')
if __name__=='__main__':run()
