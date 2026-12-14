"""Construct per-object stellar models, potential contaminating neighbors and all public clocks."""
from alignment import *
def paths():
 q=read(D/'headers.csv');return list(dict.fromkeys(v['pair']for v in q))
def zone(T,R,M,L=0.):
 if not T or not R or not M or M<=0. or R<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R**2*(T/5772.)**4
 def period(c):return 365.256*(L/sum(v*y**i for i,v in enumerate(c)))**.75/math.sqrt(M)
 return period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16])
def model():
 q=paths();m={v['KIC']:v for v in read(D/'metadata.csv')};allk={v['KIC']for v in read(D/'headers.csv')}
 f=json.loads((D/'cones.json').read_text());near={};hosts={};out=[]
 ap={v['source_id']:v for p in sorted((D/'static').glob('ap_*.csv'))for v in read(p)}
 prior={v['KIC']:v for v in read(D/'proposal.csv')}
 cat={v['KIC']:v for v in read(D/'static/cross.tsv')}
 ksc={v['kepid']:v for v in read(K/'ks.csv.gz')if v['kepid']in allk}
 val=lambda k:float(k)if k else 0.
 for k in q:
  u=m[k];g=f[k][0];c=cat[k];v=ap[g['source_id']];s=prior[k];t=ksc[k]
  models={}
  for key,T,R,M,L in [('prior',float(s['T']),float(s['R']),float(s['M']),None),('gsp',val(v['teff_gspphot']),val(v['radius_gspphot']),val(v['mass_gspphot']),None),('flame',val(v['teff_gspphot']),val(v['radius_flame']),val(v['mass_flame']),val(v['lum_flame']))]:
   z=zone(T,R,M,L)
   if z:models[key]=[*z,T,R,M]
  if k=='9508904':
   h=next(w for w in read(D/'static/ullman1.tsv')if w['KIC']==k)
   T,R,M=map(float,[h['Teff'],h['R*'],h['M*']])
   models['spectroscopy']=[*zone(T,R,M),T,R,M]
  hosts[k]=models;z=models.get('gsp')or models.get('flame')or models['prior']
  base=float(g['phot_g_mean_mag']);comp=[]
  for y in f[k][1:]:
   dist=min(sep(y,g,yr)for yr in EPOCHS[1:6]);dg=val(y['phot_g_mean_mag'])-base
   fr=10.**(-.4*dg);w=1/(1.+(dist/6.0)**5)
   comp.append(dict(id=y['source_id'],sep=dist,dG=dg,ratio=fr,w=w,pm_known=bool(y['pmra']),kind=y['phot_variable_best_class']))
  comp.sort(key=lambda b:b['sep']);near[k]=comp
  flux=sum(w['w']*w['ratio']for w in comp)
  p=z[0]*1.16;eff=val(t['dutycycle'])*val(t['dataspan']);nev=eff/p
  dur=.8*1.815*z[3]*(p/z[4])**(1./3.)
  picks=[(1.5,'rrmscdpp01p5'),(3.,'rrmscdpp03p0'),(6.,'rrmscdpp06p0'),(12.,'rrmscdpp12p0')]
  choices=[(h,val(t[y]))for h,y in picks if val(t[y])>0.]
  rms=choices[0 if dur<=choices[0][0]else -1][1]
  for (a,lo),(b,hi)in zip(choices,choices[1:]):
   if a<dur<=b:rms=lo*(hi/lo)**(math.log(dur/a)/math.log(b/a))
  sn=.81e6*(.0091577*1.6/z[3])**2/rms*math.sqrt(nev)/(1.+flux)
  flagged=any(c[y]=='1'for y in ['FlEBGaia','FlEBKepler','FlNSS','FlGaiaVarBin','FlRVvar'])
  vmin=lambda lim:min((x['sep']for x in comp if x['dG']<=lim),default=99.)
  astrometry=val(g['ruwe'])<1.4 and val(g['ipd_frac_multi_peak'])<6 and not flagged and c['FlagCMD']not in ['Photometric_Binary','Giant_Branch']
  p1=max(b[0]for b in models.values());p2=min(b[1]for b in models.values())
  out.append(dict(KIC=k,TIC=u['TIC'],dr4=u['source_id'],nknown=s['nknown'],host=s['hosts'],T=z[2],R=z[3],M=z[4],P=z[0],end=z[1],inmax=p1,outmin=p2,nmodel=len(models),nev=nev,z16=sn,duration=dur,cdpp=rms,G=base,ruwe=g['ruwe'],ipd=g['ipd_frac_multi_peak'],flagged=flagged,cmd=c['FlagCMD'],class4=g['phot_variable_best_class'],dG3=vmin(3),dG6=vmin(6),dG9=vmin(9),crowd6=flux,Ncomp=s['Ncomp'],astrometry=astrometry,grade=('A'if astrometry and vmin(6)>3.97 and flux<.22 else 'B')))
 write(D/'screen.csv',out);save(D/'near.json',near);save(D/'model.json',hosts)
 for r in out:print(r['KIC'],r['grade'],r['host'][:16],round(r['R'],3),round(r['P'],2),round(r['inmax'],2),round(r['nev'],1),round(r['z16'],1))
 kois=[r for r in read(K/'koi.csv.gz')if r['kepid']in allk]
 tce=[r for r in read(K/'tce.csv.gz')if r['kepid']in allk];ps=[]
 for p in read(K/'ps.csv.gz'):
  for k in allk:
   r=m[k]
   if r['TIC']and r['TIC']==p['tic_id'].split(' ')[-1]or p['gaia_dr3_id'].split(' ')[-1]in (r['source_id'],r['GaiaDR3']):ps.append(dict(KIC=k,**p))
 for name,v in [('kois',kois),('tce',tce),('ps',ps)]:
  v.sort(key=lambda b:(int(b.get('kepid')or b.get('KIC')),b.get('pl_name','')))
  write(D/(name+'.csv'),v);print(name,len(v))
 for r in tce:
  if not any(t['kepid']==r['kepid']and abs(float(t['koi_period'])/float(r['tce_period'])-1.)<.002 for t in kois):
   print('additional TCE',r['kepid'],r['tce_period'],r['tce_time0bk'],r['tce_model_snr'])
 for r in ps:
  if not any(t['kepid']==r['KIC']and abs(float(t['koi_period'])/float(r['pl_orbper'])-1.)<.002 for t in kois):print('additional published',r['KIC'],r['pl_name'],r['pl_orbper'])
if __name__=='__main__':model()
