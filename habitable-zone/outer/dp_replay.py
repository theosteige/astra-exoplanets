"""Offline reproducibility for discovery-only inter-facility metadata and the Southern RV identity audit."""
import os,sys
from pathlib import Path
DIR=Path(__file__).resolve().parent
os.chdir(DIR)
import dp_projection as frozen
from dp_bias import replay
from dp_mask import *
def compare(path,items):
    expected=read(path)
    if len(expected)!=len(items):raise ValueError((str(path),len(expected),len(items)))
    for idx,(a,b)in enumerate(zip(expected,items)):
        if list(a)!=list(b):raise ValueError((str(path),'schema'))
        for key,y in b.items():
            x=a[key]
            if x==str(y):continue
            if isinstance(y,(float,np.floating))and np.isclose(float(x),y,rtol=1.e-8,atol=1.e-8,equal_nan=True):continue
            raise ValueError((str(path),idx,key,x,str(y)))
def verify():
    data=json.loads(Path('dp_manifest.json').read_bytes())
    for name,h in data['files'].items():
        q=Path(name)
        if q.is_symlink()or not q.resolve().is_relative_to(DIR)or dig(q)!=h:raise ValueError(name)
    print('manifest',len(data['files']),flush=True)
def perform():
    d=replay(read(DP/'neid_protocol.csv'))
    for k,v in d.items():compare(DP/k,v)
    assert len(d['matches.csv'])==51 and len(d['aliases.csv'])==636
    # Positive control, adverse signatures and close pairs all survive in the published output.
    assert any(v['name1']=='GL876'and v['name2']=='IL Aqr'for v in d['matches.csv'])
    assert all(v['survey1']!='irc'or v['name1']!='Gl617B'for v in d['matches.csv'])
    assert len([v for v in d['matches.csv'] if v['name2']=='*  61 Vir'])==3
    data=state()
    for k,v in data.items():compare(DST/(k+'.csv'),v)
    assert Counter(x['status']for x in data['resolved'])==dict(binary64=26,exact=7,quarantine=1)
    assert sum(x['gaia_interval_rows']==2 for x in data['resolved'])==6
    assert sum(not x['dr2_number_agrees']for x in data['tic_map'])==5
    assert {x['tic']for x in data['tic_map']if x['local_conflict']}=={'34068883'}
    assert all(x['linked']for x in data['tic_map'])
    route,matches,receipt=frozen.ids(staged=frozen)
    compare(DST/'routes.csv',route);compare(DST/'guard.csv',matches)
    if receipt!=json.loads((DST/'route_inputs.json').read_bytes()):raise ValueError('projection')
    assert sum(v['n']for v in route)==188310 and len(matches)==146
    print('PASS',len(data['resolved']),'directions',len(data['buckets']),'DR3 rows',len(data['tic_map']),'TICs',len(route),'routes',len(matches),'guards',flush=True)
if __name__=='__main__':
    verify()
    if sys.argv[1:]==['--full']:perform()
    elif sys.argv[1:]!=['--verify']:raise ValueError('use --full or --verify')
