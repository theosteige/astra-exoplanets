"""Static mask around prior geometric metadata owner directions."""
from identity import *
def check():
 limit()
 prior={v['KIC']for r in ('innerguard','innerguard2','gap','opal')if (D.parent/r/'headers.csv').is_file()for v in read(D.parent/r/'headers.csv')}
 prior.update(v['peer']for v in read(D.parent/'conservative/owner_veto.csv')if v['exclude']=='1')
 arr=[]
 with gzip.open(P/'refs/kepler/ks.csv.gz','rt')as f:
  for v in csv.DictReader(f):
   if v['kepid']in prior:arr.append(dict(KIC=v['kepid'],ra=v['ra'],dec=v['dec']))
 assert len(arr)==len(prior)and {v['KIC']for v in read(D/'past_apertures.csv')}<=prior
 write(D/'past_apertures_full.csv',arr)
 print('past geometric owners',len(arr))
if __name__=='__main__':check()
