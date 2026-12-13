"""Re-extract profiles at exact clocks selected in either search.
Keep the unmodified seed predictions, even for pairs with unresolved aliases.
"""
from short_check import *
from lightcurves import getobs
import json,sys
def run_wide(keys,tag):
    result=[];summary=[]
    f=SOUT/f'{tag}.csv'
    if f.exists():raise FileExistsError(f)
    for key in keys:
        path=R/'visits'/(key+'.json')
        r=SimpleNamespace(**json.loads(path.read_bytes()))
        t=r.tic;label=key.split('_')[-1]
        if r.sign!=1:raise ValueError('invalid sign')
        for s,h in r.sources:
            src=CURVE/str(t)/f'{s:03d}.json'
            assert src.with_suffix('.npz').exists() and json.loads(src.read_bytes())['archive_sha256']==h,(key,s)
        for typ in ['pdc','sap']:
            q=analyze(t,r.period,r.epoch,r.hours/24.,typ,label)
            if q:result.append(q)
        summary.append([key,sha(path.read_bytes())])
        print(key,round(r.period,6),flush=True)
    u=pd.DataFrame(result);u.to_csv(f,index=False)
    f.with_suffix('.json').write_text(json.dumps(dict(utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
        paths=summary,result=sha(f.read_bytes()),src=sha(Path(__file__).read_bytes())),indent=1))
    print(u[u.typ=='pdc'][['tic','p','dur_hr','amp','model','raw_z','sharp_z','harm_z','raw_ne','raw_worst','raw_dep']].round(2).to_string(index=False))
if __name__=='__main__':
    from types import SimpleNamespace
    run_wide(sys.argv[2:],sys.argv[1])
