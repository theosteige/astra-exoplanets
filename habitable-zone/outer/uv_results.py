"""Deterministic reductions from exactly the registered 187 discovery velocities."""
from uv_scan import *
import sys
def run(code,dest=UV/'results'):
    D=audit_D(code)
    if not dest.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
    dest.mkdir(exist_ok=False)
    table=all_results(D)
    for key,value in table.items():
        if not value:continue
        write(dest/(key+'.csv.gz'),value)
        print(key,len(value),flush=True)
    for a in table.get('decisions',[]):
        print(a['host'],*[round(float(a[q]),5)for q in ('P','K','Msini','Z','p7_adj','p30_adj')],a['test_proposal'])
    for a in table.get('unusable',[]):print(a)
if __name__=='__main__':run(sys.argv[1])
