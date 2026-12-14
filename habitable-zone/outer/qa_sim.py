"""No velocities. Confirm waveform convention and dry-run the entire discovery analysis."""
from qa_scan import *
def simulate():
    so,dr=optical();hours=sets(so,dr,roles());hours.pop('R')
    seed=7251819
    rng=np.random.default_rng(seed);test=26.28
    stars={}
    for name,t in hours.items():
        sigma=3.6 if name=='IR'else 1.65
        y=-1.67*np.sin(2*np.pi*(t-TE)/PB)+3.45*template(t,test)[:,0]+rng.normal(0,sigma,len(t))
        data=SimpleNamespace(name=name,t=t,y=y,err=np.full(len(t),sigma),act={q:rng.normal(size=len(t))for q in ACT[name]})
        for pipe in ['primary','raw','ccf','equal']:stars[name,pipe]=data
    out=experiment(stars,255)
    for k,table in out.items():
        if not table or any(set(x)!=set(table[0])for x in table):raise ValueError(k)
    peak=out['peaks'][0];ctrl=out['controls'][0]
    if abs(peak['period']-test)>.06 or ctrl['z']<=0. or min(x['z']for x in out['transfer'])<=0.:raise ValueError('mock')
    return dict(study='synthetic signals, historical dates only',seed=seed,n=255,P=test,returned=peak['period'],K=peak['K'],truth=3.45,ctrl=ctrl,transfer=out['transfer'],IR=out['checkIR'][0])
if __name__=='__main__':
    mock=simulate()
    path=QA/'dryrun.json'
    if not path.exists():jwrite(path,mock)
    elif json.loads(path.read_bytes())!=mock:raise ValueError('changed synthetic')
    print('synthetic',mock['returned'],mock['K'],mock['ctrl']['z'])
