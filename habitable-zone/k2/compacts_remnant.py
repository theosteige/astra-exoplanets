"""Later Kepler-only catalog guard applied before any discovery projections."""
from pathlib import Path
import pandas as pd,numpy as np
from compacts_headers import keep,blob,sha,stamp,GUARD
from nearby_catalog import guard
from compacts_history import F
from compacts_status import AUTH
import sys,json
H='e1d6f2947cae8edfd59bcf800b582901ef30f992b037009a60232f8ce575691c'
dest=F/'remnant.json'
def run(online=False):
    if online:
        assert not AUTH.exists()
        src=Path('../ttv/remnant/proposal.csv')
        assert sha(src.read_bytes())==H
        z=pd.read_csv(src,dtype={'KIC':str})[['KIC','ra','dec']]
        assert len(z)==12
    else:
        q=json.loads(dest.read_bytes())
        assert q['reference_sha']==H
        z=pd.DataFrame(q['static'])
    u=pd.read_csv(GUARD,dtype={'epic':str,'Gaia':str,'tid':str}).query('group_clear').copy()
    d,_,v=guard(u,z.copy(),(None,None,None,'ra','dec'),400.,(-1.5,0.,16.,17.5,23.,27.,29.))
    assert not v.any() and min(d)>400. and len(u)==81
    if online:
        keep(dest,blob(dict(utc=stamp(),reference_sha=H,code=sha(Path(__file__).read_bytes()),source='ttv/remnant/proposal.csv',
            minimum=float(min(d)),static=z.to_dict('records'),compared=len(u),scope='Subsequent metadata guard only. No exposures.')))
    else:
        assert q['minimum']==min(d)and q['code']==sha(Path(__file__).read_bytes())
        if AUTH.exists():assert q['utc']<json.loads(AUTH.read_bytes())['utc']
    print('Remnant minimum separation',min(d))
if __name__=='__main__':run('--snapshot'in sys.argv)
