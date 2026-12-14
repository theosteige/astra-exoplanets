"""Approximate planning sensitivity and resolution, no light curves, masks or images."""
from bridge import fields,rows,D,publish,Counter
import math,json,statistics
def val(x,default=None):
 try:v=float(x)
 except (ValueError,TypeError):return default
 return v if math.isfinite(v)else default
def at(x,epoch):
 dt=epoch-float(x['ref_epoch']);ra,dec=map(float,[x['ra'],x['dec']])
 return ra+dt*val(x['pmra'],0.)/3.6e6/math.cos(math.radians(dec)),dec+dt*val(x['pmdec'],0.)/3.6e6
def from_at(a,b):
 return 3600.*math.hypot((a[0]-b[0])*math.cos(math.radians(b[1])),a[1]-b[1])
def zone(T,R,M,L=0.):
 if not T or not R or not M or M<=0. or R<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R**2*(T/5772.)**4
 def period(c):return 365.256*(L/sum(v*y**i for i,v in enumerate(c)))**.75/math.sqrt(M)
 return period([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),period([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16])
def predict(t,z,crowd):
 p=z[0]*1.16;eff=val(t['dutycycle'])*val(t['dataspan']);nev=eff/p
 dur=.80*1.815*z[3]*(p/z[4])**(1/3.)
 picks=[(1.5,'rrmscdpp01p5'),(3.,'rrmscdpp03p0'),(6.,'rrmscdpp06p0'),(12.,'rrmscdpp12p0')]
 choices=sorted((h,val(t[y]))for h,y in picks if val(t[y],0)>0.)
 def noise(y):
  if y<=choices[0][0]:return choices[0][1]
  if y>=choices[-1][0]:return choices[-1][1]
  for (a,u),(b,v)in zip(choices,choices[1:]):
   if a<y<=b:return u*(v/u)**(math.log(y/a)/math.log(b/a))
 rms=noise(dur)
 sn=.81e6*(.0091577*1.6/z[3])**2/math.sqrt(1.)/rms*math.sqrt(nev)/(1.+crowd)
 return nev,sn,dur,rms
def run():
 q={i['KIC']:i for i in rows(D/'guards.csv')};f,link,missing=fields();assert not missing
 ap={v['source_id']:v for n in ['0','36','72']for v in rows(D/f'field/ap_{n}.csv')}
 out=[];hosts={};near={}
 for s in rows(D/'targets.csv'):
  k=s['KIC'];g=q[k]
  if g['conflict']=='1':continue
  obj=f[k][0];ident=obj['source_id'];assert ident==s['dr4_id']
  dr3=link[k]['dr3'];v=ap[ident];r=val(obj['ruwe'],val(dr3.get('ruwe')));ipd=val(obj['ipd_frac_multi_peak'],val(dr3.get('ipd_frac_multi_peak')))
  windows=[2009.5,2011.5,2013.5];p=[at(obj,year)for year in windows]
  G=val(obj['phot_g_mean_mag']);comp=[]
  for y in f[k][1:]:
   a=[at(y,yr)for yr in windows];dist=min(from_at(b,c)for b,c in zip(a,p));dg=val(y['phot_g_mean_mag'])-G
   fr=10.**(-.4*dg);w=1/(1.+(dist/6.0)**5)
   comp.append(dict(id=y['source_id'],sep=dist,dG=dg,ratio=fr,w=w,pm_known=bool(y['pmra']),kind=y['phot_variable_best_class']))
  comp.sort(key=lambda b:b['sep']);near[k]=comp
  flux=sum(w['w']*w['ratio']for w in comp)
  vmin=lambda lim:min((x['sep']for x in comp if x['dG']<=lim),default=99.)
  flagged=any(s[y]=='1'for y in ['FlEBGaia','FlEBKepler','FlNSS','FlGaiaVarBin','FlRVvar'])
  astrometry=(r is not None and r<1.4 and ipd is not None and ipd<6 and not flagged and s['FlagCMD']not in ['Photometric_Binary','Giant_Branch'])
  models={}
  for key,T,R,M,L in [('prior',float(s['T']),float(s['R']),float(s['M']),None),('gsp',val(v['teff_gspphot']),val(v['radius_gspphot']),val(v['mass_gspphot']),None),('flame',val(v['teff_gspphot']),val(v['radius_flame']),val(v['mass_flame']),val(v['lum_flame']))]:
   res=zone(T,R,M,L)
   if res:models[key]=[*res,T,R,M]
  z=models.get('gsp')or models.get('flame')or models['prior']
  nev,sn,dur,rms=predict(s,z,flux)
  p1=max(b[0]for b in models.values());p2=min(b[1]for b in models.values())
  physical=z[3]<=1.1 and z[2]<=5300 and p1<p2
  direct=astrometry and physical and vmin(6.)>3.97 and flux<.22
  viable=direct and nev>=4.2 and sn>=4.25
  hosts[k]=models
  out.append(dict(KIC=k,dr4=ident,TIC=s['TIC'],nknown=int(s['nknown']),npublished=int(float(s['npublished'])),host=s['match'],tier=s['tier'],T=z[2],R=z[3],M=z[4],P=z[0],end=z[1],inmax=p1,outmin=p2,nmodel=len(models),nev=nev,z16=sn,duration=dur,cdpp=rms,nq=len(s['ti'].split(',')),G=G,ruwe=r,ipd=ipd,flagged=flagged,cmd=s['FlagCMD'],class4=obj['phot_variable_best_class'],motion=link[k]['motion'],dG3=vmin(3.),dG6=vmin(6.),dG9=vmin(9.),crowd6=flux,Ncomp=s.get('Ncomp',''),astrometry=astrometry,physical=physical,direct=direct,viable=viable,tess_flag=g['tess_flag']))
 out.sort(key=lambda q:(q['nknown'],q['z16']),reverse=True)
 publish('screen.csv',out)
 for name,data in [('near',near),('model',hosts)]: (D/(name+'.json')).write_text(json.dumps(data,indent=1,allow_nan=False)+'\n')
 for key in ['astrometry','physical','direct','viable']:
  good=[x for x in out if x[key]];print(key,len(good),'known',sum(x['nknown']>0 for x in good),'multi',sum(x['nknown']>1 for x in good),'cool',sum(x['T']<3900. for x in good),'strong',sum(x['z16']>11 for x in good),'Q',sum(x['nq']for x in good))
 for x in out:
  if x['nknown']<1:continue
  fmt=lambda c:round(x[c],2)if isinstance(x[c],float)else x[c]
  print(*map(fmt,['KIC','nknown','T','R','P','nev','z16','ruwe','ipd','dG6','crowd6','astrometry','direct','viable']),x['host'][:17])
if __name__=='__main__':run()
