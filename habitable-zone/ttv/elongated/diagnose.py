"""Discovery-only activity and alias checks without any test allocation access."""
from evidence import *
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
def rotation(data):
 s=[]
 for z,t,y,ys,sd,*_ in data:
  smooth=median_filter(y,size=161,mode='nearest');clean=y-smooth;scale=mad(clean)
  clean=np.clip(clean,-4.*scale,4.*scale)
  if len(t)<100:continue
  freq,power=LombScargle(t,clean).autopower(minimum_frequency=.144,maximum_frequency=10.0,samples_per_peak=10.)
  peaks=find_peaks(power,distance=8)[0];ix=peaks[np.argsort(-power[peaks])[:4]]
  s.append(dict(q=z['q'],mad=scale,peaks=[dict(period=float(1./freq[j]),power=float(power[j]))for j in ix]))
 return s
def aliases(data,u,g,rot):
 p,d,e=u['P'],u['d'],u['E']
 # Blank all nominal periods before testing extra predicted events. Evaluate at
 # shorter periods using two widths, never counting any nominal event twice.
 factors=set(range(2,12));eps=u['d']*4.5
 for q in [g,*[v['peaks'][0]['period']for v in rot if v['peaks']and v['peaks'][0]['power']>.055]]:
  if q>0:factors.update(round(p/q*r)for r in (.5,1.,2.))
 cut=[]
 for m,t,y,s,sd,a,b,*_ in data:
  h=abs(residual(t,p,e))>1.75*d+LC
  cut.append((m,t[h],y[h],s[h],sd,a,b,None,None))
 out=[]
 for factor in sorted(n for n in factors if n>=2 and p/n>max(5.*LC,2.8*d)):
  for width in sorted(set([d,max(1.85*LC,d*factor**(-1/3))])):
   candidate=dict(u,P=p/factor,d=width)
   new=observations(cut,candidate)
   distinct=[v for v in new if v['n']%factor and abs(residual(v['t'],p,e))>1.75*d+LC]
   assert all(abs(residual(v['t'],p,e))>1.75*d+LC for v in distinct)
   metric=measure(distinct)
   out.append(dict(factor=factor,period=p/factor,hours=width*24.,**metric))
 return out
def analyze(k,i,root):
 v=allocation()[0][k]
 s=load(root/f'scan/{k}.json');u=s['dip'if i>0 else 'bright'][abs(i)-1];p,d,e=u['P'],u['d'],u['E']
 data=prepare(k,root/'derived')
 rot=rotation(data)
 g=load(BASE/'gaia_lookup.json')['vari_rotation_modulation']['rows']
 g=next((float(t['best_rotation_period'])for t in g if int(t['KIC'])==k and t['best_rotation_period']),0.)
 rseen={int(m['q']):m for m in rows(BASE/'calendar.csv')};pred={}
 for q in map(int,v['test'].split()):
  a,b=map(float,[rseen[q]['start'],rseen[q]['end']]);pred[q]=[n for n in range(math.ceil((a-e)/p),1+math.floor((b-e)/p))]
 initial=observations(data,u);measurements=measure(initial)
 base=[dict(wide=wide,degree=deg,**measure(observations(data,u,wide=wide,degree=deg)))for wide,deg in [(2.8,1),(3.2,2),(4.,2),(5.1,2),(4.2,3)]]
 alt=aliases(data,u,g,rot);common=[r for r in alt if r.get('nominal',0)>3.5 and r.get('sap_z',0)>3.]
 lookup={int(m['q']):(m,t,y,ys,sd)for m,t,y,ys,sd,*_ in data}
 observed=[]
 for x in initial:
  m,t,y,ys,sd=lookup[x['q']];t0=x['t'];h=(abs(t-t0)<4.*d)
  phase=(t[h]-t0)/d;flux=y[h]*u['sign'];base1=abs(phase)>.78
  co=np.polynomial.polynomial.polyfit(phase[base1],flux[base1],2)
  res=flux-np.polynomial.polynomial.polyval(phase,co)
  err=max(mad(res[base1]),.9*sd)
  obs=dict(**x,min_out=float(min(res[base1]/err)),max_out=float(max(res[base1]/err)),max_in=float(max(res[~base1]/err)),scatter=err)
  observed.append(obs)
 result=dict(KIC=k,choice=i,trial=u,gaia_rotation=g,rotation=rot,measured=measurements,events=observed,alternative_detrending=base,aliases=alt,approximate_test_cycles=pred)
 folder=root/'diag';folder.mkdir(exist_ok=True);pout=folder/f'{k}_{i}.json'
 pout.write_text(json.dumps(result,indent=1,allow_nan=False)+'\n')
 show=lambda m,key:round(float(m.get(key,0)),2)
 print(k,i,round(p,5),'R',round(109.076*float(v['R'])*math.sqrt(max(measurements.get('mean',0.),0.)*1.e-6),2),'rotation',round(g,5),[round(t['peaks'][0]['period'],5)for t in rot],'reserve_windows',list(map(len,pred.values())),flush=True)
 print('  z',*[show(t,'nominal')for t in base],'L',show(measurements,'loo'),show(measurements,'loq'),'coherent extras',[(t['factor'],show(t,'nominal'))for t in common[:8]],flush=True)
 print('  timing',[(t['q'],round(t['signal'],1),round(t['min_out'],1))for t in observed[:18]],flush=True)
if __name__=='__main__':
 for v in sys.argv[1:]:
  q=list(map(int,v.split(',')));analyze(q[0],q[1]if len(q)>1 else 1,Path(os.environ.get('ELONGATED_ROOT',str(BASE))))
