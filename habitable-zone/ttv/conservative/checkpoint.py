"""Discovery-phase sign-balanced shortlist and model stress tests. No access to test photometry."""
from evidence import *
from collections import Counter
from design import save,index
def rejected(x):
 a=[]
 get=lambda k:float(x.get(k)or 0.)
 for k,h in [('events',6 if x['group'].startswith('smooth')else 4),('quarters',3),('predicted_n',2),('predicted_q',2),('z',6.85 if x['group'].startswith('smooth')else 5.85),('nominal',6.0),('safe_z',5.15),('sap_z',4.9),('loo',3.65),('loq',3.0),('predicted_z',3.8),('neff',2.1)]:
  if not get(k)>=h:a.append(k)
 if get('predicted_n')==2 and (get('nominal')<7.8 or get('predicted_z')<3.75*math.sqrt(2.)):a.append('thin')
 if get('events')==4 and (get('nominal')<7.45 or get('loo')<4.2):a.append('few_events')
 if not 0.<get('Rp')<=2.60:a.append('radius')
 if not .35<=get('dur_ratio')<=1.36:a.append('duration')
 if not abs(get('oddeven'))<=3.35:a.append('parity')
 if not get('max_share')<=.68:a.append('dominant_event')
 return a
def stress(x,b):
 gates=dict(seasons=2,loseason=2.6,z=7.15 if x['group'].startswith('smooth')else 6.3,
             median_robust=5.75,median_sap=5.25,median_omit=3.9,drop=4.5,drop_sap=3.7,min_z=4.75,predicted_z=4.)
 record={**x,**b}
 return [k for k,v in gates.items()if not float(record.get(k)or 0.)>=v]
def screen(root,label):
 r=rows(root/(label+'.csv.gz'));out=[]
 for x in r:
  x['first_reasons']=' '.join(rejected(x))
  if not x['first_reasons']:out.append(x)
 save(root/(label+'_reasons.csv.gz'),[dict(KIC=x['KIC'],group=x['group'],idx=x['idx'],sign=x['sign'],reasons=x['first_reasons'])for x in r])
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
   f=fit
   assert len(events)==int(t['events'])
   a,bz,c,rz,rzs,sq=[b[z]for z in ['median_robust','median_sap','median_omit','drop','drop_sap','min_z']]
   pz=f.get('nominal',0.);ps=f.get('sap_z',0.)
   assert not mask(int(t['KIC']))
   reasons=stress(t,b);gate=not reasons
   score=.26*min(q['z'],9.5)+.16*float(t['loo'])+.21*a+.12*min(bz,a+1.5)+.11*min(rz,rzs+.65)+.14*min(a+.8,pz,ps+.8)
   details[key]=dict(fit=fit,events=events,alternate=alt,worst_cadence=cen)
   out.append(dict(key=key,gate=gate,stress_reasons=' '.join(reasons),score=score,masked=pz,masked_sap=ps,**b,**t))
 out.sort(key=lambda v:-v['score'])
 if out:save(root/(label+'_stress.csv'),out)
 else:(root/(label+'_stress.csv')).write_text('key,gate,score,KIC,sign,group,idx,P\n')
 (root/(label+'_detail.json.gz')).write_bytes(gzip.compress(json.dumps(details,separators=(',',':'),allow_nan=False).encode(),mtime=0))
 print('kept',Counter((v['group'])for v in out if v['gate']))
 for v in [z for z in out if z['gate']][:16]:
  print(v['key'],*(round(float(v[x]),5 if x=='P'else 2)for x in ['P','Rp','score','median_robust','median_sap','drop','drop_sap','masked','predicted_z']))
if __name__=='__main__':assess(Path(sys.argv[1])if len(sys.argv)>1 else BASE,sys.argv[2]if len(sys.argv)>2 else 'evidence')
