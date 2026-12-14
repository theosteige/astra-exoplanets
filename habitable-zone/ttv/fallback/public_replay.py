"""Optional fresh restoration of the 413 hash-locked public train records. No test or pixel requests."""
import argparse,tempfile,subprocess,sys
from reproduce import *
def run():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--first',type=int,default=1);p.add_argument('--last',type=int,default=34)
 p.add_argument('--workers',type=int,choices=[1,2],default=1)
 args=p.parse_args();assert 1<=args.first<=args.last<=34
 manifest=integrity()
 with tempfile.TemporaryDirectory(prefix='kepler-public-')as tmp:
  root=Path(tmp)
  subprocess.run([sys.executable,'-B',str(D/'discovery.py'),'--release',manifest['remote'],'--workers',str(args.workers),'--start',str(args.first),'--end',str(args.last),'--dest',str(root),'--reference',str(D/'derived')],check=True)
  n=count=0
  for v in read(D/'roster.csv'):
   if not args.first<=int(v['index'])<=args.last:continue
   stem=v['KIC'];fresh=load(root/(stem+'.json'));old=load(D/'derived'/(stem+'.json'))
   assert digest(root/(stem+'.npz'))==old['product']==fresh['product']
   assert fresh['array_sha256']==old['array_sha256']and fresh['mode']=='public'
   assert fresh['sources']==old['sources']
   n+=1;count+=len(fresh['sources'])
  print('Public D reconstruction matched',n,'stars and',count,'files',flush=True)
if __name__=='__main__':run()
