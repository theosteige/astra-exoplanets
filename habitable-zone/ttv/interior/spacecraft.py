"""Instrumental-alias checks using only discovery epochs. No data-only veto from nominal period ratios."""
from checkpoint import *
from fractions import Fraction
NOMINAL=372.5
def combined(xs):
 wt=sum(x['error']**-2 for x in xs)
 return sum(x['depth']/x['error']**2 for x in xs)/math.sqrt(wt)if wt else None
def diagnostics(t,u,k,meta,details):
 ch={z['q']:z['CHANNEL']for z,*_ in t};ev,base=safe(t,u)
 channels=sorted(set(ch[e['q']]for e in ev))
 def sub(k,keep):return [z for z in ev if (ch[z['q']]==k)==keep]
 grouped=[dict(ch=j,n=len(sub(j,True)),z=combined(sub(j,True)),omitted=combined(sub(j,False)))for j in channels]
 # Match annual recurrences only if remote from every forecast transit and sampled in this direction's training.
 ticks=centers(u);seen=[];others=[]
 for e in ev:
  for m in [-3,-2,-1,1,2,3]:
   q=e['t']+NOMINAL*m
   if not 120.<q<1600.:continue
   if any(abs(t-q)<max(.5,1.25*u['d'])for t in ticks)or any(abs(t-q)<1.25*u['d']for t in seen):continue
   trial=observations(t,dict(P=3000.,E=q,d=u['d'],sign=u['sign']))
   if trial:
    seen.append(q);others.extend(trial)
 # List the closest small integer ratio but never interpret the local mismatch as a p-value.
 ratio=Fraction(u['P']/NOMINAL).limit_denominator(12);match=NOMINAL*float(ratio)
 weighted=[(2.*math.pi*e['t']/NOMINAL,max(0.,e['signal']))for e in ev]
 max_season=max([sum(y for (a,y),e in zip(weighted,ev)if ch[e['q']]==z)for z in channels]+[0.])
 concentration=abs(sum(complex(math.cos(x),math.sin(x))*y for x,y in weighted))/max(1.e-9,sum(y for x,y in weighted))
 same=[]
 for i,b in enumerate(ev):
  for a in ev[:i]:
   q=abs(b['t']-a['t']);m=round(q/NOMINAL)
   if m>0 and abs(q-m*NOMINAL)<u['d']:same.append([a['q'],b['q'],q-m*NOMINAL])
 # Assumed first-order superperiod with any known orbit, not an estimate of perturbing mass.
 known=[]
 for p in map(float,meta['periods'].split()):
  a,b=sorted((p,u['P']))
  for order in range(2,7):
   diff=(b/a)*(order-1.)/order-1.
   if abs(diff)<.1:known.append(dict(period=p,order=order,detuning=diff,superperiod=1./max(1.e-10,abs(order/b-(order-1.)/a))))
 label=details['key']
 rec=dict(key=label,KIC=k,group=details['group'],rank=details['idx'],sign=u['sign'],trial_period=u['P'],width_h=u['d']*24.,ratio=str(ratio),period_difference_seconds=86400.*(u['P']-match),channel_count=len(channels),max_channel_fraction=max_season/max(1.e-9,sum(y for x,y in weighted)),circular_concentration=concentration,annual_pairs=len(same),other_annual=len(others),other_z=combined(others),original_z=combined(ev),leave_channel_z=min((a['omitted']for a in grouped if a['omitted']is not None),default=None))
 return rec,dict(template=u,grouped=grouped,primary=ev,annual_translations=others,close_pairs=same,first_order=known)
def run(root):
 selected={e['key']for e in rows(root/'evidence_stress.csv')}if (root/'evidence_stress.csv').is_file()else set()
 info=allocation()[0];out=[];detail={}
 for k,h in info.items():
  path=root/f'scan/{k}.json'
  if not h['science']=='1' or not path.exists():continue
  t=prepare(k,root/'derived');state=load(path)
  for j in ('linear','smooth','offset'):
   for s in ('dip','bright'):
    group=j+'_'+s
    for idx,u in enumerate(state[group]):
     key=f'{k}_{group}_{idx}'
     if idx and key not in selected:continue
     v,m=diagnostics(t,u,k,h,dict(key=key,group=group,idx=idx));out.append(v);detail[key]=m
 save(root/'spacecraft.csv',out)
 (root/'spacecraft.json.gz').write_bytes(gzip.compress(json.dumps(detail,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 for sign in (1,-1):
  z=[v for v in out if v['sign']==sign];print('Signed sample',sign,len(z),'strongest detector >60%',sum(t['max_channel_fraction']>.60 for t in z),'period within 30s of m/n ≤12',sum(abs(t['period_difference_seconds'])<30 for t in z))
 for e in out:
  if e['key']=='6443274_smooth_dip_0':print(e)
if __name__=='__main__':run(Path(sys.argv[1])if len(sys.argv)>1 else BASE)
