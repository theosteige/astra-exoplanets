"""Lock the historical CHEOPS subset and static publications, without reading arrays."""
from lh_io import *
from datetime import datetime,timezone
def seal():
    p=P/'lock.json'
    if p.exists():raise FileExistsError
    files=set(P.glob('*.json'))|set(P.glob('*.csv'))|set(Path('.').glob('lh_*.py'))
    files.update([C/n for n in ['allocation.json','products.json.gz','visits.csv','tess.csv','products.csv','published.csv','controls.csv','hosts.csv']])
    files.update(Path(k)for k in ['LH_PLAN.md','tt_public.py','tt_reports.py','tt_roster.py','tt_rank.py'])
    stamp=dict(created=datetime.now(timezone.utc).isoformat(),files={str(f):sha(f)for f in sorted(files)},role='LHS 1903, 27 previously opened discovery CHEOPS visits and 3 TESS discovery sectors. All reserves and RVs excluded.')
    p.write_text(json.dumps(stamp,indent=2,sort_keys=True)+'\n');code=sha(p)
    print(code,len(files),'files',len(allowed(code)),'products',sum(f.stat().st_size for f in files),'bytes')
if __name__=='__main__':seal()
