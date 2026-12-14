"""Retry only missing public target JSON, preserving each failed attempt receipt."""
from prior_live import *
def run(k):
 folder=Z/'prior'/str(k)
 assert folder.is_dir()
 row=load(folder/'screen.json')
 if (folder/'target.json').exists():return
 metadata.P=folder
 attempt=folder/'first_incomplete.json'
 if not attempt.is_file():metadata.save(attempt,row)
 tid=row['TIC']
 for query in ('id='+tid+'&json','json&id='+tid,'id='+tid+'&json=1'):
  key='target.json';b=fetch(key,'https://exofop.ipac.caltech.edu/tess/target.php?'+query,cap=4_000_000)
  if not b:continue
  rec=json.loads(b);assert str(rec['basic_info']['tic_id'])==tid
  live(k);return
 raise RuntimeError('JSON still missing')
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):run(k)
