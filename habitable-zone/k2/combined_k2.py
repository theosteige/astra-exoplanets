"""Post-test K2 discovery analysis of EPIC 212609826.

C17 missed the locked combined requirement. These cross-checks and refits
do not revise the verdict. No TESS timestamps, fluxes, pixels or RVs enter.
"""
from joint import *
from check_products import address,records
from prep import get
from register_212609826 import authorized,C17
from verify_212609826 import RESULT
from stellar_stress import E,PATH,predict,rotate
from depth_stress import save
from astropy.io import fits
from scipy.special import logsumexp
from scipy.ndimage import median_filter
from functools import lru_cache
SEAL='1e71378aa1f63ccd794ec1d096d00b87310f88e6826944ef071130af67008ff4'
OUTCOME='82b26d45c35a7e1beca92434993d0a6e7ec7d63b41b1948e5da86b39b1bb1d4f'
BASE=PATH/'combined'
CYCLES={6:np.arange(5),17:np.arange(54,58)}
@lru_cache()
def initial():
 authorized(SEAL)
 assert sha(RESULT.read_bytes())==OUTCOME
 x=json.loads(RESULT.read_bytes())
 assert x['outcome']=='miss'
 return np.array(x['primary']['dip']['parameters'])
@lru_cache()
def pixels(c):
 initial();assert c in CYCLES
 if c==6:
  records(E,c,'tpf')
  key=f'checks/{E}/tpf_6.fits.gz'
 else:
  key=f'combined/{E}/tpf_17.fits.gz'
  if not get(key,address(E,c,'tpf')):raise ValueError('no C17 pixel file')
 p=A/key
 with fits.open(p,memmap=False)as h:
  assert h[0].header['KEPLERID']==E and h[0].header['CAMPAIGN']==c
  assert h[1].header['TIMESYS']=='TDB'and h[1].header['BJDREFI']==2454833
  return h[1].data.copy(),h[2].header.copy(),h[2].data.copy(),h[0].header.copy(),json.loads(p.with_suffix(p.suffix+'.json').read_bytes())
@lru_cache()
def lc(c,kind='PDC',mask=1130799):
 assert c in CYCLES;initial()
 if kind=='K2SFF':
  b,v=retrieve(E,c)if c==6 else retrieve(E,17,'test',verifier=lambda e,q:(e==E and q==17 and authorized(SEAL)['test']==17))
  if c==17:assert v['sha256']==json.loads(RESULT.read_bytes())['sff_source']['sha256']
  return (*series(b),v)
 if kind=='ALT'and c==17:
  u=json.loads((C17/'k2phot.json').read_bytes())
  b=get(f'records/{E}/212609826P-ic20150523a.csv',u['url']);assert sha(b)==u['sha256']
  rows=list(csv.DictReader(x for x in b.decode().splitlines()if not x.startswith('#')))
  use=np.array([a['fmask'].lower()=='false'for a in rows])
  t=np.array([float(a['t'])-2454833. for a in rows])
  f=np.array([float(a['fdt_t_roll_2D']or'nan') for a in rows]);v=u
 else:
  if c==6:
   which='ever'if kind=='ALT'else'mast'
   a,h,s=records(E,c,which)
   v=json.loads((A/f'checks/{E}/{which}_{c}.fits.json').read_bytes())
  elif c==17:
   key=A/f'test/{E}_pdc17.fits'
   v=json.loads(key.with_suffix('.fits.json').read_bytes())
   assert sha(key.read_bytes())==v['sha256']==json.loads(RESULT.read_bytes())['pdc_source']['sha256']
   with fits.open(key,memmap=False)as z:a,h,s=z[0].header.copy(),z[1].header.copy(),z[1].data.copy()
  assert h['BJDREFI']==2454833 and h['TIMESYS']=='TDB'
  col={'PDC':'PDCSAP_FLUX','SAP':'SAP_FLUX','ALT':'FCOR'}[kind]
  t=s['TIME'].astype(float);f=s[col].astype(float)
  use=(s['QUALITY'if kind=='ALT'else'SAP_QUALITY'].astype(int)&mask)==0
 ok=use&np.isfinite(t)&np.isfinite(f)&(f>0)
 return t[ok],(f[ok]/np.median(f[ok])-1.)*1.e6,v
def rotperiod(t,y,params):
 # Restrict fit to the vicinity of the narrow 0.443 d modulation.
 return rotate(t,y,dict(period=params[1],first=params[0]))
def views(kind='PDC',mask=1130799,h=5,radius=3.,cut=3.5,degree=2,bound=3.5,
          center=None,duration=.045,return_detail=False):
 if center is None:center=initial()
 e,p=center[:2];items=[];detail=[]
 for c,js in CYCLES.items():
  t,y,v=lc(c,kind,mask)
  peak=rotperiod(t,y,center)
  sig=mad(np.diff(y)[np.diff(t)<CAD*1.5])*.707106781
  omit=abs(phase(t,p,e))<max(.16,.85*duration)
  for j in js:
   mid=e+j*p;take=abs(t-mid)<max(.21,duration*bound+.02)
   x=t[take];z=y[take]
   if h:
    model,sd=predict(t,y,x,mid,peak,h,radius,omit)
    z=z-model
   else:sd=sig
   use=z<cut*sd if h and cut else np.ones(len(x),dtype=bool)
   w=win(x[use],z[use],max(sig,sd),mid,duration,degree,bound)
   detail.append(dict(camp=c,cycle=int(j),center=mid,prot=peak,rawsig=sig,sd=sd,removed=int(sum(~use)),accepted=w is not None))
   if w:
    w.camp=c;w.j=int(j);w.frac=j/57.;items.append(w)
 return (items,detail) if return_detail else items
def inspect():
 print('initial',initial(),flush=True)
 rows=[]
 for c in CYCLES:
  data,h,mask,ph,meta=pixels(c)
  print('c',c,'channel',ph['CHANNEL'],'shape',mask.shape,'x,y',h['CRPIX1'],h['CRPIX2'],flush=True)
  rows.append(dict(camp=c,which='TPF',n=len(data),sha256=meta['sha256'],url=meta['url']))
  for k in ['PDC','K2SFF','ALT']:
   t,y,v=lc(c,k)
   rows.append(dict(camp=c,which=k,n=len(t),sha256=v['sha256'],url=v['url']))
   print(k,len(t),'rot',round(rotperiod(t,y,initial()),8),'med',round(mad(y)),flush=True)
 for k in ['PDC','K2SFF','ALT']:
  w=views(k);e,p,d,g,depth=initial()
  ev=[diagnostics(L,e,p,d,g)for L in w]
  print(k,'events',len(w),[round(a['z'],2)for a in ev],flush=True)
 save(BASE/'sources.csv',rows)
if __name__=='__main__':inspect()
