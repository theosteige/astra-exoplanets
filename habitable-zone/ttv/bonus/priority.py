"""Screen exact source aliases in public file snapshots before registering the cohort."""
from pathlib import Path
import sys,csv,subprocess,bisect
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent))
from single_catalog import files,records,load,save,digest,readcat,REFS
def source():
 alias={};terms={};dons={}
 t={row['ID']:row for row in csv.DictReader((D/'tic_aliases.csv').open())}
 for r in csv.DictReader((D/'opportunity.csv').open()):
  if r['clear4']!='True'or 'ECL' in r['classes']:continue
  k=r['KIC'];u=t[k];tic=u['TIC'];don=r['donor'];dons[k]=don
  assert u['KIC']==k and u['KIC_match']=='True'
  s=[k,f'KIC {k}',f'KIC{k}',f'TIC {tic}',tic,r['source_id'],r['dr4'],u['GAIA'],u['2MASS']]
  if don!='-1':s.extend([don,f'KIC {don}',f'KIC{don}'])
  terms[k]=[v for v in dict.fromkeys(s) if len(v)>=6]
  for name in terms[k]:alias.setdefault(name.lower().encode(),set()).add(k)
 assert len(terms)==len(t)==28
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
 tce=readcat('tce.csv.gz');koi=readcat('koi.csv.gz')
 ids=set(map(int,terms))|set(map(int,dons.values()))-{-1}
 ep={name:{str(k):df[df.kepid==k][col].to_list() for k in sorted(ids) if (df.kepid==k).any()}for name,df,col in [('tce',tce,'tce_period'),('koi',koi,'koi_period')]}
 save(D/'local.json',dict(terms=terms,hits=hits,sources=hist,dr25=ep,receipts={n:load(str(REFS/(n+'.csv.gz'))+'.meta')for n in ['tce','koi']}))
 print('Archive',ep,'public hits',{k:v for k,v in hits.items()if v})
if __name__=='__main__':source()
