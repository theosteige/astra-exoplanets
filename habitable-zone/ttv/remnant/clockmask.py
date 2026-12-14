"""Static calendar masks only. No measured photometry or pixel data are read."""
from pathlib import Path
import csv,io,gzip,itertools,math,hashlib,json
D=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
digest=lambda p:sha(p.read_bytes())
def rows(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def save(p,seq):
 a=io.StringIO();w=csv.DictWriter(a,fieldnames=list(seq[0]));w.writeheader();w.writerows(seq)
 b=a.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
def index(name):return {v['KIC']:v for v in rows(D/name)}

def masks():
 from shortlist import WATCH
 keep=set(WATCH)
 spec={r["KIC"]:r for r in rows(D/"identity.csv")if r["KIC"]in keep}
 assert len(spec)==5
 mapped={r["TIC"]:k for k,r in spec.items()}
 planets=[dict(KIC=mapped[r["tic_id"].split()[-1]],**r)for r in rows(D/"all_ps.csv")if r["tic_id"].split()[-1]in mapped]
 save(D/"ps.csv",planets)
 save(D/"kois.csv",[r for r in rows(D/"all_kois.csv")if r["kepid"]in keep])
 conflicts={r["host"]for r in rows(D/"neighbor_shield.csv")if r["conflict"]=="1"}
 assert conflicts&keep=={"9458266"}
 arc=[r for r in rows(D/"adjacent.csv")if r["KIC"]=="9458266"]
 assert len(arc)==1 and (arc[0]["peer"],arc[0]["DcrossH"],arc[0]["HcrossD"])==("9458375","11","6")
 for k,r in spec.items():
  if k!="9458266":continue
  r["train"]=" ".join(i for i in r["train"].split() if i!="11");r["test"]=" ".join(i for i in r["test"].split() if i!="6")
  assert r["train"]==arc[0]["peerD"].replace(" 6 "," ")and r["test"]==arc[0]["peerH"].replace(" 11 "," ")
  r["nq"]="15"
  r["dutycycle"]=str(float(r["dutycycle"])*15./17.)
 save(D/"pilot.csv",list(spec.values()))

 arch=rows(D/'static/KeplerARCH_20231117.csv');ps=rows(D/'ps.csv')
 ko=rows(D/'kois.csv');tce=rows(D/'tce.csv')
 cuts=[];audit=[]
 def check(a,p,e,h,n):
  p0=float(a['Period']);e0=67.+float(a['Epoch'])
  ratio=round(p/p0);assert ratio in (1,3) and abs(p/p0-ratio)<.002
  delta=max(abs(((e+m*p-e0+.5*p0)%p0-.5*p0)*24.)for m in range(math.floor((120.-e)/p),math.ceil((1600.-e)/p)+1))
  audit.append(dict(KIC=a['KIC'],KOI=a['KOI'],label=n,period=p,epoch=e,hours=h,period_multiple=ratio,drift_h=delta,required_halfwidth_h=delta+.5*h+.25))
  return delta+.5*h+.25
 for a in arch:
  k=a['KIC']
  if k not in keep:continue
  p=float(a['Period']);e=float(a['Epoch'])+67.;d=float(a['tdur'])
  if p<=0:continue
  b=max(1.15*d+.5,.7)
  if p<.5:
   assert a['KOI']=='1843.03';b=.94
  label='K'+a['KOI'].zfill(8)
  for v in ko:
   if v['kepid']==k and v['kepoi_name']==label:
    b=max(b,check(a,float(v['koi_period']),float(v['koi_time0bk']),float(v['koi_duration']),label));label=v['kepler_name']or label
  for v in ps:
   if v['KIC']==k and abs(float(v['pl_orbper'])/p-1.)<.001 and v['pl_tranmid']:
    b=max(b,check(a,float(v['pl_orbper']),float(v['pl_tranmid'])-2454833.,float(v['pl_trandur']),v['pl_name']))
    label=v['pl_name']
  for v in tce:
   if v['kepid']==k and abs(float(v['tce_period'])/p-(3. if p<.5 else 1.))<.001:
    b=max(b,check(a,float(v['tce_period']),float(v['tce_time0bk']),float(v['tce_duration']),'TCE'+v['tce_plnt_num']))
  assert b*2.<24.*p
  cuts.append(dict(kepid=k,label=label,source='ARCH',period=p,epoch=e,hours=d,halfwidth_days=b/24.,mode='periodic_template'if p<.5 else 'hard',ttv=a['TTVflag']))
 assert len(cuts)==7 and len(tce)==3 and len(audit)==len(tce)+len(ko)+sum(bool(v['pl_tranmid'])for v in ps)
 save(D/'masks.csv',cuts);save(D/'arch_match.csv',audit)


if __name__=='__main__':masks()
