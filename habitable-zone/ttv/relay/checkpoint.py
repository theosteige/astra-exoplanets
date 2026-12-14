"""Discovery-phase sign-balanced shortlist and model stress tests. No access to test photometry."""
from evidence import *
from collections import Counter
from design import save,index
def screen(root,label):
 r=rows(root/(label+'.csv.gz'));out=[]
 for x in r:
  if int(x['events'])<4 or int(x['quarters'])<3 or int(x['predicted_q'])<2 or int(x['predicted_n'])<2:continue
  if int(x['predicted_n'])==2 and (float(x['nominal'])<7.8 or float(x['predicted_z'])<3.75*math.sqrt(2.)):continue
  if x['group'].startswith('smooth')and int(x['events'])<6:continue
  if x['group'].startswith('offset')and int(x['events'])<5:continue
  get=lambda s:float(x[s])
  if min(get(k)/v for k,v in [('z',5.85),('nominal',6.0),('safe_z',5.15),('sap_z',4.9),('loo',3.65),('loq',3.0),('predicted_z',3.8),('neff',2.1)])<1.:continue
  if get('Rp')>2.65 or not .35<=get('dur_ratio')<=1.36 or abs(get('oddeven'))>3.35 or get('max_share')>.68:continue
  out.append(x)
 return out
def reduced(data,u):
 p=u['P'];e=u['E'];d=u['d'];sg=u['sign']
 cut=[];tests=[]
 for z,t,y,s,sd,*etc in data:
  h=np.ones(len(t),bool)
  for n in range(math.floor((t[0]-e)/p)-1,math.ceil((t[-1]-e)/p)+2):
   ctr=float(times(u,n));off=t-ctr;a=np.abs(off)<max(3.6*d,7*LC);inside=abs(off)<.5*(d+LC)
   if not inside.any() or sum(a&~inside)<6:continue
   base=a&~inside
   poly=np.polynomial.polynomial.polyfit(off[base]/d,y[base],2)
   r=(y-np.polynomial.polynomial.polyval(off/d,poly))*sg
   err=max(mad(r[base]),.95*sd)
   ix=np.flatnonzero(inside)[np.argmax(r[inside])];h[ix]=False
   tests.append(dict(n=n,q=z['q'],t=ctr,points=int(inside.sum()),strong=float(r[ix]/err),pos=float(np.mean(r[inside]>0)),share=float(max(r[ix],0.)/max(1.,np.sum(np.maximum(r[inside],0.)))),side=float(max(abs(r[base])/err))))
  cut.append((z,t[h],y[h],s[h],sd,*etc))
 return cut,tests
def scale(data,u):
 ev,q=safe(data,u)
 alt=[measure(observations(data,u,wide=x,degree=d))for x,d in [(2.65,1),(2.65,2),(3.2,2),(4.2,2),(5.15,2),(4.2,3)]]
 cut,cen=reduced(data,u)
 drops=measure(observations(cut,u))
 value=lambda key:float(np.median([x.get(key,0.)for x in alt]))
 a,b,c,g=[value(y)for y in ['safe_z','sap_z','loo','nominal']]
 rz=drops.get('nominal',0.);rzs=drops.get('sap_z',0.)
 minimum=min(t.get('nominal',0.)for t in alt)
 scaled=min(a,b,g)
 return ev,q,alt,cen,dict(median_robust=a,median_sap=b,median_omit=c,median_z=g,drop=rz,drop_sap=rzs,min_z=minimum,stable=scaled)
def wide_data(k,root,injection=None,null=None):
 vals=mask(k)
 return prepare(k,root/'derived',injection=injection,extra=[(p,e,w*2.)for p,e,w in vals],strict=True,null=null)
def hardfit(data,k,q):
 return measure(observations(data,q,sparse=k==usp.STAR))
def known(k,r,q,root):
 return hardfit(wide_data(k,root),k,q)
def assess(root,label):
 selected=screen(root,label);n=Counter(t['KIC']for t in selected);print('preselection',len(selected),len(n),'by sign',Counter(t['sign']for t in selected),flush=True)
 out=[];details={}
 for k in n.keys():
  d=prepare(int(k),root/'derived');s=load(root/f'scan/{k}.json')
  for t in selected:
   if t['KIC']!=k:continue
   h=t['group'];idx=int(t['idx']);q=s[h][idx]
   key=k+'_'+h+'_'+str(idx)
   assert q['P']==float(t['P'])
   events,fit,alt,cen,b=scale(d,q)
   f=known(int(k),t,q,root)
   assert len(events)==int(t['events'])
   a,bz,c,rz,rzs,sq=[b[z]for z in ['median_robust','median_sap','median_omit','drop','drop_sap','min_z']]
   pz=f.get('nominal',0.);ps=f.get('sap_z',0.)
   gate=(a>=5.75 and bz>=5.25 and c>=3.9 and rz>=4.50 and rzs>=3.7 and sq>=4.75 and pz>=4.55 and ps>=3.85 and f.get('events',0)>=3 and float(t['z'])>=6.0 and float(t['predicted_z'])>=4.0)
   score=.26*min(q['z'],9.5)+.16*float(t['loo'])+.21*a+.12*min(bz,a+1.5)+.11*min(rz,rzs+.65)+.14*min(a+.8,pz,ps+.8)
   details[key]=dict(fit=fit,events=events,alternate=alt,expanded_masks=f,worst_cadence=cen)
   out.append(dict(key=key,gate=gate,score=score,masked=pz,masked_sap=ps,**b,**t))
 out.sort(key=lambda v:-v['score'])
 if out:save(root/(label+'_stress.csv'),out)
 else:(root/(label+'_stress.csv')).write_text('key,gate,score,KIC,sign,group,idx,P\n')
 (root/(label+'_detail.json.gz')).write_bytes(gzip.compress(json.dumps(details,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 print('kept',Counter((v['group'])for v in out if v['gate']))
 for v in [z for z in out if z['gate']][:16]:
  print(v['key'],*(round(float(v[x]),5 if x=='P'else 2)for x in ['P','Rp','score','median_robust','median_sap','drop','drop_sap','masked','predicted_z']))
if __name__=='__main__':assess(Path(sys.argv[1])if len(sys.argv)>1 else BASE,sys.argv[2]if len(sys.argv)>2 else 'evidence')
