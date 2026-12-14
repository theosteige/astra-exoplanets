"""Audit sister rosters in the interval between the static plan and release."""
import json,sys
from pathlib import Path
import pandas as pd
from nearby_catalog import guard
from tail19_plan import DEST,sha,pin,store,table,quality
from tail19_fields import ASSIGNMENT

AGES=(0.,14.,16.,19.,22.,27.,28.)

def run(root):
    p=DEST/'sample.csv';assert sha(p.read_bytes())==ASSIGNMENT
    z=table(p)
    for k in ['ra','dec','pmra','pmdec']:z[k]=pd.to_numeric(z[k],errors='coerce')
    out=z[['epic','tid']].copy()
    m=dict(assignment=ASSIGNMENT,adopted_epoch=2000,years=AGES,limit=315,contacts={})
    for label,file,ids in [
        ('ground','ttv/ngts/roster.csv',(None,'tic','source_id','ra','dec')),
        ('alternate','ttv/ngts/mirror/all_guard.csv',(None,None,None,'ra','dec'))]:
        p=root/file
        x=table(p)
        d,h,v=guard(z,x.copy(),ids,315.,years=AGES)
        assert not any(v) and (len(x)==113 if label=='alternate' else True)
        out[label+'_arcsec']=d;out[label+'_hit']=h
        m['contacts'][label]=dict(rows=len(x),min_arcsec=d.min(),sha256=sha(p.read_bytes()))
    p=root/'outer/coralie/tailguard.csv'
    checks=pd.read_csv(p);assert (checks.n400==0).all()and len(checks)==5
    m['contacts']['rv']=dict(rows=len(checks),min_arcsec=checks.min_arcsec.min(),sha256=sha(p.read_bytes()))
    pin(DEST/'coralie.csv',p.read_bytes());store('crosschecks',out)
    pin(DEST/'crosschecks.json',(json.dumps(m,indent=2)+'\n').encode())
    print(m)

if __name__=='__main__':run(Path(sys.argv[1]))
