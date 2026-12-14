"""Finalize the six fields from static checks and record all band, stellar and orbit assumptions."""
from sensitivity import *
def constraints():
 v=json.loads((D/'gaia/K94_summary.json').read_text())['exact'];assert len(v)==2
 archive=next(v for v in read(D/'static/published_orbits.csv')if v['pl_name']=='Kepler-94 c')
 masses=[float(archive['pl_bmasse']),8.89*317.828]
 host=float(keyed('initial.csv')['10318874']['Mass']);root=math.sqrt(3.)
 trials=[]
 for label,P,ec,m in [('KGPS plus older RV mass',816.4,.34593,masses[0]),('KGPS projected mass',816.4,.34593,masses[1])]+[(r['solution_type'],r['period'],r['eccentricity'],masses[1]/math.sin(math.radians(r['inclination'])))for r in v]:
  h=((m+10.)/(3.*332946.*host))**(1./3.)
  for e in [0.,.05,.15]:
   x=(1.-ec-root*h)/(1.+e+root*h)
   tests=P*max(0.,x)**1.5
   trials.append(dict(source=label,P=P,mass_earth=m,outer_e=ec,trial_e=e,spacing_au_ratio=x,cap_days=tests))
 save(D/'stability.json',dict(screen_only=True,star_solar=host,trial_mass_earth=10.,adopted='KGPS plus older RV mass, trial_e=0.05',source=['https://doi.org/10.3847/1538-4365/ad0cab','https://doi.org/10.1088/0067-0049/210/2/20','Gaia DR4 NssTwoBodyOrbit'],scenarios=trials,limits='Compare periapse of c to trial apoapse with a nominal 2 sqrt(3) mutual Hill radius margin evaluated at semimajor axes. A heuristic scheduling filter only. It gives no stability result for an eccentric or inclined pair. The astrometric-only central solutions close this band.'))
 assert 124.<trials[1]['cap_days']<125.
 return trials[1]['cap_days']
def choose():
 win=constraints()
 cand=keyed('initial.csv');m=keyed('menu.csv');koi=read(D/'kois.csv');ps=read(D/'ps.csv');tce=read(D/'tce.csv')
 tri=keyed('triage.csv');fields=read(D/'field.csv');notes={};controls=[]
 ks={k for k,v in tri.items()if not v['flags']};assert len(ks)==5
 want='7870390';alt=keyed('alternate.csv')[want];assert alt['model']=='Mann 2013'
 assert set(tri[want]['flags'].split())=={'TIC_missing','calendar','no_HZ','power'}
 ks.add(want);assert ks==set(keyed('identities.csv'))
 prf=read(D/'known_prf.csv');gaia=json.loads((D/'gaia/orbits.json').read_text())['matches'];eclipses=json.loads((D/'eb_matches.json').read_text())['records']
 masks=read(D/'masks.csv');bands=[];scales=[];potential=[]
 for k in sorted(ks):
  u=tri[k];prop=cand[k];q=cast(prop)
  n=m[k];exclusions=[];w=u['warnings'].split();nom=[z for z in fields if z['host']==k and z['science']=='0']
  o=float(u['Pmin']);h=float(u['Pmax']);p0=q.prv;p1=q.pem
  if k==want:o=float(alt['h1']);h=float(alt['h2']);w.append('Mann_in_place_of_missing_TIC')
  if k=='10318874':p0=max(o,p0);p1=min(h,win);w.append('eccentric_RV_giant')
  assert p0<p1
  de=[float(t['period'])for t in masks if t['kepid']==k]
  stated=[float(z['pl_orbper'])for z in ps if z['KIC']==k]
  periods=sorted(set(de+stated))
  more=[]
  if k in eclipses:more.append(float(eclipses[k]['period']))
  if k=='10318874':more.extend([816.4]+[z['period']for z in gaia])
  record=dict(ordinary_catalog=periods,prior_modes=more,review=w)
  notes[k]=record
  if k=='10318874':record['ref']='https://doi.org/10.3847/1538-4365/ad0cab'
  frac=sum(2.*float(t['halfwidth_days'])/float(t['period'])for t in masks if t['kepid']==k)
  geo=dict(sep=min(12.,float(u['neighbor'])-.3),h1=o,h2=h,dilution=float(u['scale_R'])**2,mask=frac,pmin=p0,pmax=p1)
  group=[z for z in koi if z['kepid']==k];anchors=[z for z in prf if z['kepid']==k]
  score=model(q,n,group,anchors,geo,N=32768)
  risk=1.+max(float(u['full7']),float(u['stress']))*1.58
  stress=model(q,n,group,anchors,dict(geo,dilution=risk),N=32768)
  scales.append(dict(score,prior_weight=u['weight'],pmin=p0,pmax=p1,reduced_stress=stress['conservative'],stress_dilution=risk))
  dg6=min([float(v['deltaG'])for v in nom if float(v['sep_min'])<6.]+[99.])
  bands.append(dict(KIC=k,name=q.kepler_name,imaging=q.telescopes,Nplan=n['confirmed'],margin=u['margin'],tess_overlap=u['tess_overlap'],HZ1=o,HZ2=h,sep_image=n['sep'],sep_lower=score['sep'],primary_Rscale=u['scale_R'],field_G_flux=u['full7'],dG6=dg6,zmin=score['zmin'],zstress=score['zstress'],flags='',warnings=' '.join(w)))
  potential.append(dict(prop,pmin=p0,pmax=p1,arch_min=n['sep'],imaging_comp=0,anchors=n['anchors'],sched=score['sched3'],gap=score['sched2'],rank=score['priority'],imaged=1))
  print(k,q.kepler_name,'p',round(p0,4),round(p1,4),'HZ',round(o,4),round(h,4),'mask',round(frac,4),'weight',round(score['common'],6),'stress',round(stress['conservative'],6))
 write(D/'bands.csv',bands);write(D/'final_power.csv',scales);write(D/'potential.csv',potential);save(D/'public_periods.json',notes)
if __name__=='__main__':choose()
