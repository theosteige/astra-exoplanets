"""Same-clock signed comparison on primary discovery photometry after the second scan."""
from compare import compare
from acquire import Path,A,D,sha,write,json,sys,io,csv,sample
from collections import Counter
import math
DEST=Path('findings/depth_stress')
def selection(ledger='tmp/vet_clean.csv',limit=30):
 roster=sample();seen=set();chosen=[];n=Counter()
 early={int(z['epic'])for z in json.loads(Path('findings/multi_checks/trials.json').read_text())}
 for row in csv.DictReader(Path(ledger).open()):
  e=int(row['epic']);sg=int(row['sign'])
  if e in early or e==212563954 or len(roster[e].train)>1 or (e,sg)in seen or n[sg]>=limit:continue
  if int(row['bad'])or float(row['dr'])<.40 or float(row['dr'])>1.35 or float(row['chi'])>4.3 or float(row['rad'])>2.65:continue
  if float(row['drop'])<3.30 or min(float(row[k])for k in ['clean','raw','alt'])<5.50:continue
  v=json.loads(Path('tmp/vet',row['file']).read_bytes())['trial']
  if v['hz']=='margin':continue
  chosen.append(dict(epic=e,trial=v,sff_z=float(row['raw']),sff_drop=float(row['drop']),rating=float(row['rate'])))
  n[sg]+=1;seen.add((e,sg))
 chosen.sort(key=lambda row:(row['trial']['sign']<0,-row['rating']))
 p=DEST/'trials.json'
 b=(json.dumps(chosen,indent=1)+'\n').encode()
 if p.exists():assert b==p.read_bytes()
 else:write(p,b)
 print('Selection',sha(b),n,flush=True)
def summary(rows):
 a=[x for x in rows if x['supported']and x['depth_ppm']is not None and x['err_ppm']>0]
 if not a:return dict(z=0.,n=0,depth=0.,drop=-99.,chi=99.,worst=-99.)
 w=[x['err_ppm']**-2 for x in a]
 b=[x['depth_ppm']*u for x,u in zip(a,w)]
 h=sum(b)/sum(w)
 omit=max(range(len(a)),key=lambda i:a[i]['z'])
 return dict(z=sum(b)/math.sqrt(sum(w)),n=len(a),depth=h,drop=(sum(b)-b[omit])/math.sqrt(sum(w)-w[omit])if len(a)>1 else -99.,
  chi=sum(u*(x['depth_ppm']-h)**2 for x,u in zip(a,w))/max(1,len(a)-1),worst=min(x['z']for x in a))
def fixed(e,v):
 rows,meta=compare(e,v,('mast',))
 if not any('PDCSAP' in r['series']for r in rows):raise RuntimeError('MAST PDCSAP unavailable')
 keep=[r for r in rows if r['series']=='mast_PDCSAP_FLUX'and r['quality']in ('hard','zero')]
 v1=summary([r for r in keep if r['quality']=='hard'])
 v2=summary([r for r in keep if r['quality']=='zero'])
 return v1,v2,keep,meta
def save(p,rows):
 f=io.StringIO();w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 data=f.getvalue().encode()
 if p.exists():
  old=list(csv.DictReader(p.open()));new=list(csv.DictReader(io.StringIO(data.decode())))
  assert len(old)==len(new)
  for a,b in zip(old,new):
   for k in a:
    if a[k]==b[k]:continue
    assert math.isclose(float(a[k]),float(b[k]),rel_tol=1.e-5,abs_tol=.00003)
 else:write(p,data)
def run():
 rows=[];events=[];files=[];total=Counter();net=Counter();failure=[]
 for s in json.loads((DEST/'trials.json').read_bytes()):
  e=s['epic'];v=s['trial'];sg=v['sign']
  try:m,z,ee,meta=fixed(e,v)
  except Exception as err:failure.append(e);print('failure',e,repr(err)[:160],flush=True);continue
  events.extend(dict(trial_sign=sg,**x)for x in ee)
  files.extend(dict(epic=e,sign=sg,url=i['url'],sha256=i['sha256'])for i in meta)
  row=dict(epic=e,sign=sg,p=v['period'],r=v['estimate_rp'],flux=v['estimate_s'],sff=s['sff_z'],pdc=m['z'],clean_pdc=z['z'],
   n=m['n'],drop=m['drop'],chi=m['chi'],worst=m['worst'],depth=m['depth'])
  rows.append(row);total[sg]+=1
  if m['n']>=2 and m['z']>4.5 and m['drop']>2.8 and m['chi']<3.5 and m['worst']>-.5:net[sg]+=1
  print(e,sg,*[round(float(row[k]),2)for k in 'p sff pdc clean_pdc n drop chi worst'.split()],flush=True)
 print('total',dict(total),'retained by consistency filter',dict(net),'failures',failure,flush=True)
 if failure:raise RuntimeError('partial download')
 save(DEST/'comparison.csv',rows);save(DEST/'events.csv',events);save(DEST/'sources.csv',files)
if __name__=='__main__':
 if sys.argv[1]=='select':selection()
 elif sys.argv[1]=='run':run()
 else:raise ValueError(sys.argv[1])
