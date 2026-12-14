"""Static Furlan companion census among previously unselected prime Kepler hosts. No measurements."""
from pathlib import Path
import collections,csv,json,gzip,hashlib,math
D=Path(__file__).resolve().parent;P=D.parent/'interior';S=D.parent.parent
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def tsv(p):
 w=[s.strip('\r\n').split('\t')for s in p.read_text().splitlines()if s.strip() and not s.startswith('#')]
 return [{k:v.strip()for k,v in zip(w[0],z)}for z in w if z[0].strip().isdigit()]
def save(p,a):
 with p.open('w')as f:
  w=csv.DictWriter(f,list(a[0]));w.writeheader();w.writerows(a)
def load(p):return json.loads(p.read_bytes())
def screen():
 path=P/'static_all.csv.gz';source=[x for x in rows(path)if int(x['imaging_comp'])>0]
 record=load(P/'allocation.json')
 assert digest(path)==record['sealed']['static_all.csv.gz']
 assert len(source)==35 and len(set(t['KIC']for t in source))==35
 assert not set(t['KIC']for t in source)&set(t['KIC']for t in rows(P/'design.csv'))
 full=tsv(D/'viztbl8.tsv');corr=tsv(D/'furlan_companions.tsv')
 for x in source:
  k=x['KIC'];c=[z for z in full if z['KIC1']==k];koi=str(int(x['kepoi_name'][1:6]));c2=[z for z in full if z['KOI']==koi]
  models=[z for z in corr if z['KOI']==koi]
  fmt=lambda a: ' '.join(v+':'+y for v,y in a.items()if v.startswith('D') and y)
  print(k,koi,x['kepler_name'],x['imaging_comp'],len(c),len(c2),';'.join(z['Sep']+' '+fmt(z)for z in c),[z['Avg']for z in models])
 print('Tables',len(full),len(corr),len(source))
 save(D/'potential.csv',source)
if __name__=='__main__':screen()
