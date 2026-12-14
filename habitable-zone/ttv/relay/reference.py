"""Measure cataloged signals only on the replayed training quarters. This is a sensitivity diagnostic."""
from evidence import *
from discovery import loaded,allocation
from design import save
def isolate(k,disk,period):
 # Exclude unrelated transits. Both public descriptions of the signal under study are left exposed.
 others=[m for m in mask(k)if abs(m[0]/period-1.)>.002]
 out=[]
 for z,t,s,p in loaded(k,disk):
  ok=np.ones(len(t),dtype=bool)
  for per,ep,radius in others:ok&=abs(residual(t,per,ep))>radius
  t,s,p=t[ok],s[ok],p[ok]
  if len(t)<100 or min(np.median(s),np.median(p))<=0.:continue
  y=(1.-p/np.median(p))*1.e6;ys=(1.-s/np.median(s))*1.e6/max(.15,z['CROWDSAP']or 1.)
  if k==usp.STAR:y,ys,_=usp.remove(t,y,ys)
  dy=np.diff(y)[np.diff(t)<1.1*LC]
  if len(dy)<90:continue
  out.append((z,t,y,ys,max(3.,mad(dy)/2**.5),None,None,None,None))
 return out
def run(root):
 info=allocation()[0];m=rows(BASE/'masks.csv');roster=rows(BASE/'kois.csv')
 out=[];detail={}
 for r in m:
  k=int(r['kepid']);u=info[k]
  if u['control']:continue
  p,e,h=map(float,[r['period'],r['epoch'],r['hours']]);key=r['kepid']+'_'+r['label']
  if p<1.5:continue
  td=dict(P=p,E=e,d=h/24.,sign=1)
  data=isolate(k,root/'derived',p)
  x=observations(data,td)
  raw=measure(x);mirror=measure(observations(data,dict(td,sign=-1)))
  q=next((a for a in roster if a['kepid']==r['kepid'] and abs(float(a['koi_period'])/p-1.)<.002),None)
  status=q['koi_disposition']if q else 'OTHER'
  real=raw.get('nominal');bright=mirror.get('nominal')
  if real is not None:assert abs(real+bright)<1.e-7
  detail[key]=dict(events=x,plus=raw,minus=mirror)
  out.append(dict(KIC=k,label=r['label'],source=r['source'],status=status,P=p,h=h,expected_ppm=(q['koi_depth']if q else ''),n=len(x),nq=raw.get('quarters'),z=real,mirror=bright,sap=raw.get('sap_z'),ppm=raw.get('mean'),err=raw.get('uncertainty'),omitted=raw.get('loo')))
 clean=[t for t in out if t['source']=='ARCH'and t['status']=='CONFIRMED']
 print('Known controls at catalog parameters only. P>=1.5 d',len(clean),'covered',sum(t['n']>=2 for t in clean),'z>=5',sum((t['z']or 0.)>=5. for t in clean),flush=True)
 for t in out:
  if t['P']>80 or (t['status']=='CONFIRMED'and (t['z']or 0.)<5.):print(t['KIC'],t['label'],t['n'],round(t['z']or 0.,2),round(t['sap']or 0.,2),round(t['omitted']or 0.,2))
 save(root/'reference.csv',out);(root/'reference.json.gz').write_bytes(gzip.compress(json.dumps(detail,allow_nan=False,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
