"""Reproduce the key decisions from the first K2 discovery-product stress tests."""
from pathlib import Path
from acquire import A,D,sample,sha,write
import json,csv,math
from record_checks import OUT,tojson
def source(epic,kind):
 p=A/'records'/str(epic)/kind
 if not p.exists():return json.loads((OUT/'gaia_excerpt.json').read_text())[kind]['data']
 meta=json.loads(p.with_suffix(p.suffix+'.json').read_text())
 if sha(p.read_bytes())!=meta['sha256']:raise ValueError('catalog metadata mismatch')
 return list(csv.DictReader(p.open()))
def summarize():
 target=211705744;g='657736411310949504'
 t0=next(r for r in json.loads((OUT/'trials.json').read_text())if r['epic']==target)['trial']
 dra=source(target,'nss_acceleration_astro.csv')[0]
 assert not source(target,'nss_two_body_orbit.csv')and not source(target,'binary_masses.csv')
 dr4=source(target,'dr4_nss_two_body_orbit.csv')
 fit=source(target,'dr4_nss_masses.csv')[0]
 assert dra['source_id']==fit['source_id']==g and all(q['source_id']==g for q in dr4)
 gs=source(target,'gaia_60.csv')[0]
 cap=float(fit['fluxratio_upper']);rp=t0['estimate_rp']
 orbit=[{key:v[key]for key in ['solution_type','period','period_error','inclination','eccentricity','semi_major_axis','parallax','significance']}for v in dr4]
 mass={k:fit[k]for k in 'm1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio fluxratio_lower fluxratio_upper combination_method flag'.split()}
 note=dict(epic=target,tic=int(t0['tid']),gaia=g,dr3_ruwe=float(gs['ruwe']),dr3_nss=dra['nss_solution_type'],dr3_nss_significance=float(dra['significance']),dr4_nss=orbit,dr4_masses=mass,trial_period_days=t0['period'],trial_depth_ppm=t0['depth'],trial_single_star_radius=rp,
  nominal_primary_fixed_G_as_Kepler_proxy=[rp,rp*math.sqrt(1+cap)],secondary_primary_ratio_at_1p6=(1.6/rp)**2-1,
  interpretation='A wide unresolved binary. No mass evidence for the 45.35 day trial. The reported Gaia flux-ratio limits refer to G. Kepler light ratio and host identity are not known.')
 stars=sample();a,b=stars[212563954],stars[212563850]
 sep=3600*math.hypot((float(a.ra)-float(b.ra))*math.cos(math.radians(float(a.dec))),float(a.dec)-float(b.dec))
 x=next(r for r in csv.DictReader((D/'history.csv').open())if r['epic']==str(b.epic) and r['default_flag']=='1')
 p=float(x['pl_orbper']);e=float(x['pl_tranmid'])-2454833.
 c=json.loads((OUT/'alias_trial.json').read_text())
 diffs=[1440.*math.remainder(t['tc']-e,p)for t in c['events']]
 alias=dict(epic=a.epic,neighbor_epic=b.epic,sep_arcsec_approx=sep,prior_name=x['pl_name'],prior_period_days=p,prior_bkjd=e,trial_period_days=c['trial']['period'],epoch_residual_minutes=diffs)
 z=dict(gaia_confusion=note,nearby_alias=alias)
 return tojson(z)
if __name__=='__main__':
 import sys
 b=summarize();p=OUT/'decisions.json'
 if '--write'in sys.argv:
  if p.exists():raise RuntimeError('output exists')
  write(p,b)
 else:assert p.read_bytes()==b
 print('decision digest',sha(b),flush=True)
