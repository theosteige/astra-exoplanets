"""Sky, identifier and observing-scope checks. No photometry."""
import sys,json
from pathlib import Path
import numpy as np,pandas as pd
import serendip_guard as sg
from nearby_catalog import guard
from acquire import sha
from triplet_guards import AGES
D=Path('tmp/left')
sg.RUN=D
x,z,m,g,f=sg.audit(Path(sys.argv[1]),Path('..'))
print('Initial audit',len(x),x.exclusions.value_counts(),flush=True)
fields={'ra':'ra16','dec':'dec16'}
def check(label,path,cols,lim=315.,move=True):
    q=pd.read_csv(path,dtype=str,keep_default_na=False)
    q0=x.copy();q0.ra=q0.ra16;q0.dec=q0.dec16
    n=len(q)
    if label=='ps':q['gaia_dr3_id']=q.gaia_dr3_id.str.split().str[-1]
    if move:
        u,w=cols[-2:]
        pos=[]
        for dt in AGES:
            b=q.copy()
            b[w]=pd.to_numeric(q[w],errors='coerce')
            b[u]=pd.to_numeric(q[u],errors='coerce')+dt*pd.to_numeric(q.pmra,errors='coerce').fillna(0)/(3.6e6*np.cos(np.deg2rad(b[w])))
            b[w]+=dt*pd.to_numeric(q.pmdec,errors='coerce').fillna(0)/3.6e6
            pos.append(b)
        q=pd.concat(pos,ignore_index=True)
    sep,dup,bad=guard(q0,q,cols,lim,AGES)
    z[label]=bad;z[label+'_arcsec']=sep;z[label+'_duplicate']=dup
    m['guards'][label]=dict(n=n,limit=lim,sha256=sha(path.read_bytes()),moving=move,blocked=int(sum(bad)))
    return bad
pre=Path(sys.argv[1])
extra=[]
for k,path,keys,lim,move in [
 ('serendip64','design/serendip/guards64.csv',('epic','tid','Gaia','ra16','dec16'),315.,True),
 ('wide281','../ttv/wide/pairs.csv',(None,None,None,'ra','dec'),400.,False),
 ('Knear31','tmp/knear/directions.csv',('epic','tid','GAIA','ra16','dec16'),315.,True),
 ('triplet3','design/triplet/guard.csv',('epic','tid','Gaia','ra16','dec16'),315.,True),
 ('outerrvfresh','../outer/yields/stars.csv',(None,'tic','source_id','ra16','dec16'),400.,True),
 ('companion35','../ttv/companion/identity.csv',(None,'TIC','source_id','ra16','dec16'),400.,True),
 ('bridge','../outer/kbridge/eligible.csv',('epic','tic','gaia','ra','dec'),400.,False),
 ('ps',pre/'results/ps_compact.csv',(None,'tic','gaia_dr3_id','ra','dec'),315.,False),
 ('toi',pre/'ref/nasa_toi.dat',(None,'tid',None,'ra','dec'),315.,False),
 ('ctoi',pre/'ref/exo_ctoi.dat',(None,'TIC ID',None,'RA','Dec'),315.,False)]:
    if check(k,Path(path),keys,lim,move).any():extra.append(k)
x['extra']=['|'.join(k for k in extra if row[k])for row in z.to_dict('records')]
x['use']=x['clear']&x.extra.eq('')
x['site']=x.tid.astype(str)
x['campaign_role']='none'

for key,u in [('guarded',x),('guard',z),('positions',g),('files',f)]:u.to_csv(D/(key+'.csv'),index=False,float_format='%.14g')
(D/'inputs.json').write_text(json.dumps(m,indent=2)+'\n')
print(x.sort_values('snr1',ascending=False)[['epic','tid','idproof','prior','G','prv','exclusions','extra']].round(4).head(15).to_string(index=False))
