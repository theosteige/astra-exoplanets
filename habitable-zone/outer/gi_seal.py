"""Sign the complete allocation including all archival guards."""
from gi_meta import *
from gi_fetch import verify_gi
def seal():
    q=G/'allocation.json'
    if q.exists():raise FileExistsError(q)
    files=set([*G.glob('*.json'),*G.glob('*.csv'),*Path('.').glob('gi_*.py')])
    files.update(Path('tt_'+n+'.py')for n in ['curves','fit','fetch','scan','rank','roster','reports','public'])
    files.update(Path(x)for x in ['tx_rank.py','tx_fit.py','GI_PLAN.md'])
    payload=dict(created=dt.datetime.now(dt.timezone.utc).isoformat(),files={str(p):sha(p)for p in sorted(files)},role='Exploratory timing search of 15 hosts restricted to discovery rows of allocation.csv. No independent test measurements until predictions and a new separate lock.')
    q.write_text(json.dumps(payload,sort_keys=True,indent=2)+'\n')
    code=sha(q);print(code,len(files),'dependencies',len(verify_gi(code)),'approved')
if __name__=='__main__':seal()
