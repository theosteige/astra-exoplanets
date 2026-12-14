"""Prepare a portable metadata-only forecast from the Kepler discovery archive and nominal TESS calendar."""
from metadata import *
import sys,gzip,struct
sys.path.insert(0,str(D.parent/'ridge'))
import cal
K=5780930;TIC=121660826
def make():
 b=D.parent;root=b.parent;ref=b/'relay';p=D/'tesscut.json'
 inputs=[p,ref/'roster.csv',ref/'tic.csv',ref/'trial_draws.f64',ref/'trial_index.json',ref/'evidence.csv.gz',b/'ridge/metadata/TESS_calendar.html',root/'outer/split.csv',root/'ffi/frontier_proposal.json']
 sha=lambda path:hashlib.sha256(path.read_bytes()).hexdigest()
 def readk(p):return list(csv.DictReader(p.open()))
 recorded=read(p);assert hashlib.sha256(recorded['body'].encode()).hexdigest()==recorded['sha256']
 geometry={int(v['sector']):[int(v['camera']),int(v['ccd'])] for v in json.loads(recorded['body'])['results']}
 parent={int(v['sector']):v['role']for v in readk(inputs[-2])if int(v['tic'])==TIC}
 assert not set(parent)-set(geometry)
 old=read(ref/'forecast/lock.json')
 assert all(sha(t)==old['inputs'][t.name] for t in inputs[1:6])
 host=next(v for v in readk(inputs[1])if int(v['KIC'])==K)
 tmag=next(float(v['Tmag'])for v in readk(inputs[2])if int(v['TIC'])==TIC)
 trial=next(v for v in read(inputs[4])if v['key']=='5780930_linear_dip_0')
 with gzip.open(inputs[5],'rt')as f:
  row=next(v for v in csv.DictReader(f)if v['KIC']==str(K)and v['group']=='linear_dip'and v['idx']=='0')
 assert trial['KIC']==K and not trial['discovery_pass']and float(row['P'])==trial['clock']['P']
 with inputs[3].open('rb')as f:
  f.seek(512*24*trial['id']);draw=list(struct.iter_unpack('<ddd',f.read(512*24)))
 dates=cal.dates()
 info=dict(aliases=[host[x]for x in ['KIC','TIC','2MASS','GaiaDR3']],Tmag=tmag,ra=float(host['ra16']),dec=float(host['dec16']),planet='Kepler-1492 b',geometry=geometry,calendar={k:dates[k]for k in geometry},allocation=parent,
  trial=trial['clock'],depth=[float(row['sap']),float(row['mean'])],draw=draw,beta=read(inputs[-1])['beta'],provenance={str(p.relative_to(root)):sha(p)for p in inputs},test_lock=sha(ref/'forecast/lock.json'))
 (D/'scope.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':make()
