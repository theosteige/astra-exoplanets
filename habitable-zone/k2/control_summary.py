"""Known-planet recovery and exposure-independent sign diagnostics."""
from acquire import *
from acquire_ext import ext_sample
from collections import Counter,defaultdict
from shortlist import closest
import math
def settings(stage):
 if stage in ['external','blocked']:
  return ext_sample(stage),D/stage,Path('tmp')/stage/'controls'
 if stage in ['primary','clean','pdc']:
  return sample(),D,Path('tmp')/{'primary':'results','clean':'clean','pdc':'pdc/results'}[stage]
 raise ValueError(stage)

def controls(stage):
 stars,folder,src=settings(stage);known=defaultdict(list)
 for v in csv.DictReader((folder/'history.csv').open()):
  if v['pl_orbper']and v['disposition']=='CONFIRMED':known[int(v['epic'])].append(v)
 rows=[]
 for e,r in stars.items():
  if stage in ['primary','clean','pdc']and not r.control:continue
  if not known[e]:continue
  f=src/f'{e}.json.gz'
  x=json.loads(gzip.decompress(f.read_bytes()))if f.exists()else None
  for ref in known[e]:
   if ref['default_flag']!='1':continue
   z=ref;period=float(z['pl_orbper']);clock='default'
   if not z['pl_tranmid']:
    aux=[q for q in known[e]if q['pl_name']==ref['pl_name']and q['pl_tranmid']and abs(float(q['pl_orbper'])/period-1)<.002]
    if aux:z=aux[0];clock='nondefault'
    else:clock='missing'
   pos=[];neg=[]
   if x:
    for v in x['hits']:
     if abs(v['period']/period-1.)>.003:continue
     if z['pl_tranmid'] and closest(v,z)[1]>v['duration']:continue
     (pos if v['sign']==1 else neg).append(v)
   best=max(pos,key=lambda a:a['rank_score'],default={})
   item=dict(stage=stage,epic=e,name=ref['pl_name'],control=bool(r.control),archive_period=period,clock=clock,epoch=z['pl_tranmid'],searched=bool(x),within_nominal_window=1.27<=period<=78.,positive=bool(pos),negative=bool(neg))
   for key in 'period epoch nev mes rank drop'.split():item['fitted_'+key]=best.get(key,'')
   rows.append(item)
 print(stage,len(rows),'known planets',sum(z['positive']for z in rows),'recovered',sum(z['negative']for z in rows),'opposite sign',flush=True)
 if not rows:return
 path=Path('findings')/f'known_{stage}.csv';s=io.StringIO();w=csv.DictWriter(s,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
 data=s.getvalue().encode()
 if path.exists():
  old=list(csv.DictReader(path.open()));assert len(old)==len(rows)
  for a,b in zip(old,csv.DictReader(io.StringIO(data.decode()))):
   for k in a:
    if a[k]==b[k]:continue
    assert k.startswith('fitted_')and math.isclose(float(a[k]),float(b[k]),rel_tol=.00001)
 else:write(path,data)
def sign_audit(ledger):
 a=list(csv.DictReader(Path(ledger).open()))
 out=Counter()
 for r in a:
  ok=int(r['bad'])==0 and float(r['chi'])<3.5 and float(r['dr'])>=.44 and float(r['rad'])<2.6 and float(r['drop'])>3.45 and float(r['clean'])>5.9
  sg='dips'if int(r['sign'])==1 else 'rises'
  out[sg]+=1
  if ok:
   out[sg+'_triage']+=1
   if int(r['nev'])>=3:out[sg+'_three_or_more']+=1
   if float(r['rate'])>=6.5:out[sg+'_rating_above_6p5']+=1
 print(ledger,dict(out),flush=True);return dict(out)
if __name__=='__main__':
 for stage in sys.argv[1:]:
  if stage.endswith('.csv'):sign_audit(stage)
  else:controls(stage)
