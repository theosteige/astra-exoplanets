"""Local source screens for already-public reports, independent of phase search."""
from neighbors import *
from single_catalog import files,records
import subprocess,bisect
def source():
 a=units().merge(pd.read_csv(Z/'neighbors.csv.gz',dtype={'dr4':str})[['KIC','dr4']],on='KIC',validate='1:1')
 alias={};terms={}
 for _,r in a.iterrows():
  k=int(r.KIC);s=[str(k),f'KIC {k}',f'KIC{k}',f'TIC {r.TIC}',str(r.TIC),str(r.dr4),str(r.GaiaDR3)]
  for v in [r['2MASS'],r.tm_designation]:
   if not pd.isna(v):s.extend([str(v),str(v).lstrip('J')])
  terms[k]=[v for v in dict.fromkeys(s)if len(v)>=6]
  for name in terms[k]:alias.setdefault(name.lower().encode(),set()).add(k)
 args=['rg','--no-config','--threads','1','--no-filename','--no-line-number','--text','--byte-offset','-F','-i','-o']
 for k in alias:args+=['-e',k.decode()]
 args+=['-'];hist={};hits={k:[]for k in terms}
 for p in files():
  blob=bytearray();offset=[];ids=[]
  for n,b in records(p):
   offset.append(len(blob));ids.append(n)
   blob.extend(b);blob.extend(b'\n')
  hist[p.name]=dict(sha256=digest(p),objects=len(ids))
  g=subprocess.run(args,input=bytes(blob),stdout=subprocess.PIPE)
  if g.returncode not in (0,1):g.check_returncode()
  for rec in g.stdout.splitlines():
   a,k=rec.split(b':',1);i=int(a);key=k.lower()
   assert blob[i:i+len(k)].lower()==key
   if (i and 48<=blob[i-1]<=57)or 48<=blob[i+len(k)]<=57:continue
   member=ids[bisect.bisect_right(offset,i)-1];obj=[p.name,member,k.decode()]
   for j in alias[key]:
    if obj not in hits[j]:hits[j].append(obj)
  print(p.name,len(ids),sum(map(len,hits.values())),flush=True)
  del blob
 tce=readcat('tce.csv.gz')
 events={k:tce[tce.kepid==k].tce_period.to_list()for k in terms}
 save(Z/'local.json',dict(terms=terms,hits=hits,sources=hist,dr25_tce=events,dr25_receipt=load(str(REFS/'tce.csv.gz')+'.meta')))
 print('TCE count',sum(map(len,events.values())),sum(len(v)>0 for k,v in events.items()if k not in CONTROLS))
if __name__=='__main__':source()
