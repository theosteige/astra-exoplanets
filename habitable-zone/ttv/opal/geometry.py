"""Preliminary static overlap and projection screening only. No role assignments or FITS reads."""
from inventory import *
from itertools import groupby
def projection(star,others,tab):
 ra,dc=star.ra,star.dec
 def local(r,d):
  return np.column_stack([(np.asarray(r)-ra)*np.cos(np.radians(dc))*3600.,(np.asarray(d)-dc)*3600.])
 prior=local(others.ra,others.dec)
 predict=[]
 for s in range(4):
  c=tab[2::5,4+2*s:6+2*s]
  r=np.argmin(np.linalg.norm(local(*c.T),axis=1));m=tab[r*5:r*5+5]
  z=local(*m[:,4+2*s:6+2*s].T);z=np.column_stack([z,np.ones(len(z))]);A=np.linalg.lstsq(z,m[:,[3,2]],rcond=None)[0]
  d=prior@A[:2];predict.append(d[:,0])
 return np.array(predict)
def table():
 a=pd.read_csv(D/'residual.csv.gz',dtype={'TIC':str,'GaiaDR3':str,'st_quarters':str})
 a=a[a.single&(a.nev>=4.5)&(a.sn16>=4.4)&~a.tce&(a.FlagCMD!='Photometric_Binary')&(a.nq>=2)&a.ruwe.lt(1.25)&a.model_count.ge(1)&a.mk.fillna(6.).ge(4.5)]
 priors=pd.concat([pd.read_csv(x,usecols=['KIC','ra','dec','kepmag','train','test'])for x in (FIRST,FIRST.parent.parent/'temper/roster.csv.gz')],ignore_index=True)
 points=xyz(priors.ra,priors.dec)
 rows=cKDTree(points).query_ball_point(xyz(a.ra,a.dec),125/206264.806)
 opened=set()
 for p in [FIRST.parent,FIRST.parent.parent/'temper']:
  for f in p.glob('*/prospective.json'):
   for q in json.loads(f.read_text())['targets']:opened.add(int(q['KIC']))
 corners=np.loadtxt(D.parent/'gap/static/corners.txt',skiprows=4)
 records=[]
 for v,idx in zip(a.itertuples(index=False),rows):
  star=pd.Series(v._asdict())
  js=priors.iloc[idx];flagged=any(k in opened for k in js.KIC)
  visits=[i+1 for i,x in enumerate(star.st_quarters.zfill(17))if x=='1']
  assert len(visits)==int(star.nq)
  T=set(visits);V=set(visits)
  for peer in js.itertuples(index=False):
   T&=set(map(int,peer.train.split()));V&=set(map(int,peer.test.split()))
  coords=projection(star,js,corners)if len(js)else None
  offsets=np.min(np.abs(coords),axis=1)if len(js)else np.ones(4)*999.
  near=len(js)>0
  if near:
   train=[q for q in visits if q in T and offsets[(q-1)%4]>14.]
   test=[q for q in visits if q in V and offsets[(q-1)%4]>14.]
  else:
   train=visits[:max(1,round(.63*len(visits)))];test=visits[len(train):]
  dT=np.sqrt(len(train)/len(visits));dV=np.sqrt(len(test)/len(visits))
  proxy=v.P*1.12
  fraction_t=v.available/proxy*dT**2;fraction_v=v.available/proxy*dV**2
  suitable=(len(js)==0 or (min(js.kepmag)>=12 and max(abs(js.kepmag-v.kepmag))<=3.5))and not flagged and len(js)<=1 and min(fraction_t/2.9,fraction_v/1.9)>1
  obs=dict(KIC=v.KIC,TIC=v.TIC,nq=v.nq,star_kp=v.kepmag,Ra=v.ra,Dec=v.dec,pmin=v.pmin,R=v.R,T=v.T,flag=v.FlagCMD,proxies=v.model_count,qset=' '.join(map(str,visits)),prior=' '.join(map(str,js.KIC)),pflag=flagged,npeers=len(js),priorKp=min(js.kepmag,default=99.),sep=v.old,dxmin=min(offsets),dxmax=max(offsets),merit_v=fraction_v,merit_t=fraction_t,t16=v.sn16*dT,v16=v.sn16*dV,geo=v.geo,suitable=suitable,projection_train=' '.join(map(str,train)),projection_test=' '.join(map(str,test)))
  records.append(obs)
 m=pd.DataFrame(records).sort_values('t16',ascending=False);m.to_csv(D/'preflight.csv',index=False)
 print('Total',len(m),'wide',sum(m.npeers==0),'one peer',sum(m.npeers==1),'calendar',sum(m.projection_test!=''),'pilot',sum(m.suitable))
 print(m[m.suitable][['KIC','nq','proxies','R','T','pmin','star_kp','priorKp','sep','dxmin','dxmax','t16','v16','projection_train','projection_test']].round(2).to_string(index=False))
if __name__=='__main__':table()
