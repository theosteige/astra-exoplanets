"""Inspect selected discovery-campaign clocks with EVEREST and older K2phot products."""
from inspect_211756629 import split
from depth_stress import DEST,save
from check_products import records
from prep import get
from joint import *
from pathlib import Path
F=Path('findings/secondary')
TARGETS=(212609826,211715801,212694057)
def input_data(e):
 a=sample()[e]
 for c,t,y,q in raw(a):
  yield 'K2SFF',c,t,y,q
  for label,n in [('mast','PDCSAP_FLUX'),('ever','FCOR')]:
   z=records(e,c,label)
   if not z:raise ValueError((e,c,label))
   h,header,x=z
   assert header['BJDREFI']==2454833 and header['TIMESYS']=='TDB'
   t=x['TIME'].astype(float);f=x[n].astype(float);u=x['QUALITY'if label=='ever'else'SAP_QUALITY'].astype(int)
   ok=np.isfinite(t)&np.isfinite(f)&(f>0)&((u&1130799)==0)
   q=json.loads((A/f'checks/{e}/{label}_{c}.fits.json').read_text())
   yield n,c,t[ok],(f[ok]/np.median(f[ok])-1)*1.e6,q
 root=Path('records')/str(e);z=json.loads((A/root/'fop.raw').read_text())
 for row in z['files']:
  # Only C5/C6 releases demonstrably predating the reserved campaigns.
  if row['fdate']>='2017' or 'k2phot'not in row['fdesc']or row['fid']not in ['484467','319391','437271','358811']:continue
  target=root/row['fname'];b=get(target,'https://exofop.ipac.caltech.edu/tess/get_file.php?id='+row['fid'])
  if not b or b.lstrip().startswith(b'<'):raise ValueError('file unavailable')
  if row['fname'].endswith('.pdf'):continue
  lines=list(csv.DictReader(s for s in b.decode().splitlines()if not s.startswith('#')))
  t=np.array([float(q['t'])for q in lines])-2454833.;assert 2290<t.min()<t.max()<2480
  use=np.array([q['fmask']=='False'for q in lines])
  q=json.loads((A/root/(row['fname']+'.json')).read_text())
  for name in ['fsap','fdt_t_roll_2D']:
   f=np.array([float(k[name]or 'nan')for k in lines])
   ok=use&np.isfinite(f)&(f>0)
   yield 'k2phot_'+name,a.train[0],t[ok],(f[ok]/np.median(f[ok])-1)*1.e6,q
def inspect(e):
 entry=next(x for x in json.loads((DEST/'trials.json').read_text())if x['epic']==e and x['trial']['sign']==1)
 v=entry['trial'];print('EPIC',e,'p',v['period'],flush=True)
 data={};sources=[];events=[]
 for tag,c,t,y,q in input_data(e):
  sig=mad(np.diff(y)[np.diff(t)<1.5*CAD])*.707106781
  data.setdefault(tag,[]).append((c,t,y,sig))
  sources.append(dict(source=tag,epic=e,campaign=c,n=len(t),start=float(min(t)),end=float(max(t)),sig=float(sig),url=q['url'],sha256=q['sha256']))
 for label,a in data.items():
  events.extend(split(a,v,label))
 save(F/str(e)/'events.csv',events);save(F/str(e)/'series.csv',sources)
if __name__=='__main__':
 for e in list(map(int,sys.argv[1:]))or TARGETS:inspect(e)
