"""Seal CT discovery-only files and historical markers."""
from ct_fit import *
def seal():
    z=T/'allocation.json'
    if z.exists():raise FileExistsError
    input_paths=set([*T.glob('*.json'),*T.glob('*.csv'),*T.glob('*.csv.gz'),*Path('.').glob('ct_*.py')])
    input_paths.update(Path(q)for q in ['CT_PLAN.md','tt_fit.py','tt_rank.py','tt_roster.py','tt_curves.py','tt_scan.py','tt_fetch.py','tt_public.py','tt_reports.py','tx_rank.py','tx_fit.py','gi_meta.py','gi_eb.py','gi_fit.py','gi_fetch.py','gi_wide.py','ttv/lock.json','ttv/objects.csv','ttv/visits.csv.gz'])
    payload=dict(files={str(f):sha(f)for f in sorted(input_paths)},created=utc(),purpose='CT discovery-only timing cohort. No new exposure, no external measurement access. Use only original signed discovery extracts.')
    z.write_text(json.dumps(payload,indent=2,sort_keys=True)+'\n')
    code=sha(z);print(code,len(input_paths),'files',len(access(code)),'discovery products')
if __name__=='__main__':seal()
