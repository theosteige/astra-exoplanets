"""Lock the strongest unmasked discovery brightening with the same weighting as the dip."""
from predict import *
def build_mirror(k):
 f=BASE/'forecast'/str(k)
 assert not (f/'lock.json').exists()
 u=load(BASE/'primary'/f'{k}.json')['bright'][0]
 series=prepare(k)
 # posterior() takes the primary flux residual from column 3. Its weights
 # are estimated symmetrically using the masked residual and white scatter.
 data=[(m,t,-y,-s,err,*rest)for m,t,y,s,err,*rest in series]
 p,g=posterior(u,data)
 out=dict(KIC=k,allocation=H,trial=u,prediction=p,interpretation='Frozen discovery-only brightening, mirrored in the test.')
 (f/'mirror.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
 b=io.StringIO();np.savetxt(b,g,fmt='%.15g',delimiter=',',header='P,E,d,depth,error,z,weight',comments='')
 (f/'mirror.csv.gz').write_bytes(gzip.compress(b.getvalue().encode(),mtime=0))
 print(k,'mirror',np.round(p['mean'],6),flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):build_mirror(k)
