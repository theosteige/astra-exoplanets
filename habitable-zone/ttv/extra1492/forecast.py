"""Use only committed timing draws and public sector metadata. No observation access."""
from pathlib import Path
import statistics as st,json,math,random,hashlib
D=Path(__file__).resolve().parent
def quant(z):
 x=sorted(z);return [x[round(q*(len(x)-1))]for q in [.025,.5,.975]]
def calculate():
 v=json.loads((D/'scope.json').read_text());assert v['test_lock']=='c42a743b2c08d1b2baa06e5a189f124bb8dc56303a4aad2d0afe8514b709c79f'
 ra,dec=map(math.radians,(v['ra'],v['dec']));pole=math.radians(27.12825)
 b=math.degrees(math.asin(math.sin(pole)*math.sin(dec)+math.cos(pole)*math.cos(dec)*math.cos(ra-math.radians(192.85948))))
 u=v['Tmag']-14.;model=[1.,u,max(0.,u)**2,int(abs(b)<22.),int(abs(b)<12.),1.,0.]
 noise=max(330.,math.exp(sum(w*z for w,z in zip(model,v['beta']))))
 p,e,d=[v['trial'][m]for m in ['P','E','d']];duration=d*24.
 rows=[];rng=random.Random(1492)
 for s in sorted(v['calendar'],key=int):
  a,z=v['calendar'][s]
  n=round((2167.+.5*(a+z)-e)/p);t=e-2167.+p*n
  delta=[24.*(de+n*dp)for de,dp,amp in v['draw']];trend=st.median(delta)
  actual=[t+x/24. for x in delta]
  def overlap(bound):return sum(a-bound-.5*d<=x<=z+bound+.5*d for x in actual)
  status=v['allocation'].get(s,'unassigned')
  out=dict(sector=int(s),role=status,btjd_start=a,btjd_end=z,cycles=n,expected=t,margin_days=min(t-a,z-t),timing_offset_hours=quant(delta),nominal=overlap(0.),padding_2d=overlap(2.))
  if overlap(0.):
   stress=[x+rng.gauss(0.,2.)for x in delta for _ in range(32)]
   out['stress_offset_h']=quant(stress)
   def attenuation(errors):
    return st.mean(max(0.,1.-abs(x-trend)/duration)for x in errors)
   out['sensitivity']=[]
   for sigma in [noise,800.,500.]:
    for depth in v['depth']:
     z0=depth*math.sqrt(duration)/sigma
     out['sensitivity'].append(dict(noise_ppm1h=sigma,depth_ppm=depth,ideal_z=z0,blur_z=z0*attenuation(delta),stress_z=z0*attenuation(stress),threshold4_noise=depth*math.sqrt(duration)/4.))
  rows.append(out)
 indep=[v for v in rows if v['role']!='discovery'and v['nominal']]
 assert len(indep)==1 and indep[0]['sector']==40
 print('Catalog T',v['Tmag'],'latitude',round(b,4),'hourly FFI estimate',round(noise,2),'ppm')
 print('Nominal opportunities',[(r['sector'],r['role'],round(r['expected'],5))for r in rows if r['nominal']])
 print('S40',indep[0]['timing_offset_hours'],[(round(m['ideal_z'],3),round(m['blur_z'],3),round(m['stress_z'],3))for m in indep[0]['sensitivity']])
 return dict(hours=duration,model_ppm1h=noise,galactic_latitude=b,rows=rows)
if __name__=='__main__':
 obj=calculate();path=D/'calendar.json'
 if path.exists():assert obj==json.loads(path.read_text())
 else:path.write_text(json.dumps(obj,indent=1)+'\n')
