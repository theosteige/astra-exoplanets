"""Replay allocations against synthetic signs before opening any D products."""
from jv_search import *
def dryrun(n=255):
    rng=np.random.default_rng(199)
    _,sets,_,_=masks();sets.pop('R')
    base={};period=15.387
    for k,t in sets.items():
        instrument='IR'if k=='ctrl'else k
        e=2.1 if instrument=='IR'else 1.7
        y=(17.09*ctrl_wave(t)if k=='ctrl'else 5.6*template(t,period)[:,0]+3.1*template(t,389.7)[:,1])+rng.normal(0,e,len(t))
        table=[dict(arm=k,night=int(ti),t=ti,y=yi,err=e,**{a:rng.normal()for a in DIAG[instrument]})for ti,yi in zip(t,y)]
        for pipe in ['primary','raw','minus','ccf','equal']:base[k,pipe]=table
    result=scan(base,n)
    best=result['peaks'][0];c=result['controls'][0];null=result['null']
    if abs(best['P']-period)>.02 or c['z']<=0. or min(r['z']for r in result['transfer'])<0. or len(null)!=3:raise ValueError('direction or search')
    for key,y in result.items():
        if not y or any(set(z)!=set(y[0])for z in y):raise ValueError('table shape '+key)
    return dict(scope='timing and synthetic values only',seed=199,injection=period,recovered_period=best['P'],K=best['K'],ctrl=c['z'],min_transfer=min(a['z']for a in result['transfer']),grids=result['eligibility'][0]['frequencies'],N=n,controls687=recurring())
if __name__=='__main__':
    result=dryrun()
    f=JV/'synthetic.json'
    if f.exists():
        if result!=json.loads(f.read_bytes()):raise ValueError('replay drift')
    else:jwrite(f,result)
    print('dry run',result['recovered_period'],result['ctrl'],result['min_transfer'])
