"""Postselection feasibility of the measured Kepler-138 timing template. No new observations."""
from design import *
import statistics as st
def branch():
 k='7603200';tag=k+'_offset_dip_2'
 trial=read(D/'scan'/f'{k}.json')['offset_dip'][2]
 metadata=json.loads(gzip.decompress((D/'evidence_detail.json.gz').read_bytes()))[tag]
 row=next(v for v in rows(D/'roster.csv')if v['KIC']==k)
 assert trial['inner']==38.23 and trial['j']==2 and trial['k']==1 and not next(v for v in rows(D/'evidence_stress.csv')if v['key']==tag)['gate']=='True'
 assert {v['q']for v in metadata['events']}<=set(map(int,row['train'].split()))
 return row,trial,metadata
def projected(n,y):
 assert len(n)==len(y)and len(n)>3
 u=st.mean(n);v=st.mean(y);s=sum((a-u)*(b-v)for a,b in zip(n,y))/sum((a-u)**2 for a in n)
 return [b-v-s*(a-u)for a,b in zip(n,y)]
def rms(y):return math.sqrt(st.mean(t*t for t in y))
def calc():
 row,u,meta=branch()
 p=u['P'];mass=float(row['M'])*332946.0487
 amp=math.hypot(u['A'],u['B'])*1440.
 cycles=[v['n']for v in meta['events']];w=2.*math.pi*(p/u['inner']-2.)
 imposed=[1440.*(u['A']*math.sin(w*j)+u['B']*math.cos(w*j))for j in cycles]
 res=projected(cycles,imposed);summary=[]
 for inner in [38.23,38.2409969]:
  delta=p/(2.*inner)-1.;superperiod=abs(2./p-1./inner)**-1
  # Lithwick, Xie & Wu 2012, eq. 9. Use a loose |g|=2 stress factor.
  scale=p*1440./(math.pi*2.*abs(delta)*mass)
  for z in [0.,.10,.20,.40]:
   gain=scale*(2.+1.5*z/abs(delta))
   summary.append(dict(period=inner,superperiod=superperiod,delta=delta,zfree=z,g_abs=2.,minutes_per_earth=gain,predicted_max_minutes=.43*gain,high_mass_max_minutes=1.06*gain,mass_for_fitted_amplitude=amp/gain))
 circ=1.816*float(row['R'])*(p/float(row['M']))**(1./3.)
 out=dict(candidate_template_only=True,stellar_mass_solar=float(row['M']),earth_per_sun=332946.0487,observed_template_amplitude_minutes=amp,observed_template_detrended_rms_minutes=rms(res),duration_minutes=1440.*u['d'],central_circular_hours=circ,cycles=cycles,residual_minutes=res,analytical_scenarios=summary,
 references=['https://doi.org/10.1088/0004-637X/761/2/122','https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-138','https://doi.org/10.1038/s41550-022-01835-4','https://arxiv.org/abs/2604.16297'],
 limits='The fitted sinusoid describes selected photometric peaks. These are not measured individual transit times. A first-order perturbative estimate cannot rule out high eccentricity, alternative orbits, higher-order effects or additional planets.')
 (D/'timing_check.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
 print('Template amplitude, detrended RMS, duration [min]',amp,rms(res),u['d']*1440.)
 for row in summary[1:4]:print('Assumed Z',row['zfree'],'nominal minutes',row['predicted_max_minutes'],'mass to mimic [Earth]',row['mass_for_fitted_amplitude'])
if __name__=='__main__':calc()
