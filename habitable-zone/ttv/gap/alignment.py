"""Contemporaneous proper motions and nearest associations in two Gaia releases, with a brightness veto."""
from identity import *
def acquire():
 data=json.loads((D/'cones.json').read_text());cat=read(D/'static/cross.tsv')
 ids=[data[a['KIC']][0]['source_id']for a in cat]
 assert len(set(ids))==len(cat)==78
 fields=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 cols='source_id,'+','.join(v+suffix for v in fields for suffix in ('','_lower','_upper'))
 for i in range(0,len(ids),32):
  q=tap('ap_'+str(i),f"SELECT {cols} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(ids[i:i+32])+')')
  if q is not None:print('A/P',len(q),'of',len(ids[i:i+32]))
 fields='source_id,ref_epoch,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak'
 ids=[v['GaiaDR3']for v in cat]
 for i in range(0,len(ids),40):
  q=tap('dr3_'+str(i),f"SELECT {fields} FROM gaiadr3.gaia_source WHERE source_id IN ("+','.join(ids[i:i+40])+')')
  if q is not None:print('Cross',len(q),'of',len(ids[i:i+40]))
if __name__=='__main__' and sys.argv[1]=='acquire':acquire()

EPOCHS=[2000.,2009.,2010.,2011.,2012.,2013.5,2016.,2017.5,2027.]
def position(a,y):
 dt=y-float(a.get('ref_epoch')or 2000.)
 return float(a['ra'])+float(a.get('pmra')or 0)*dt/3.6e6/math.cos(math.radians(float(a['dec']))),float(a['dec'])+float(a.get('pmdec')or 0)*dt/3.6e6
def sep(a,b,y):
 ra,d=position(a,y);r,e=position(b,y)
 return math.degrees(2*math.asin(math.hypot(math.sin(math.radians(d-e)/2),math.sqrt(math.cos(math.radians(d))*math.cos(math.radians(e)))*math.sin(math.radians(ra-r)/2))))*3600
def index():
 data=json.loads((D/'cones.json').read_text());cat=read(D/'static/cross.tsv')
 dr3={v['source_id']:v for p in sorted((D/'static').glob('dr3_*.csv'))for v in read(p)}
 pairs={v['KIC']:v for v in read(D/'pairs.csv')}
 ap={v['source_id']:v for p in sorted((D/'static').glob('ap_*.csv'))for v in read(p)}
 fields={};sky={}
 assert len(dr3)==len(pairs)==len(cat)==len(ap)==78
 for z in cat:
  k=z['KIC'];a,*scene=data[k];b=dr3[z['GaiaDR3']];g=float(a['phot_g_mean_mag']);x=pairs[k];u=ap[a['source_id']]
  sky[k]=a
  width=max(sep(a,b,y)for y in EPOCHS)
  flag=[];notes=[]
  if not a['pmra']or not a['pmdec']or not b['pmra']or not b['pmdec']:flag.append('no_pm')
  if width>.25 or a['sep']>1.0 or abs(g-float(b['phot_g_mean_mag']))>.1:flag.append('link')
  if float(x['kepmag'])<12.0 or g<11.9:flag.append('bright')
  if float(a['ruwe']or 9.)>1.40 or float(z['RUWE']or 9.)>1.40:notes.append('ruwe')
  if z['FlBinUnion']=='1':notes.append('binary')
  if z['FlEBKepler']=='1'or z['FlEBGaia']=='1'or 'ECL'in a['phot_variable_best_class']:flag.append('eb')
  s=[(min(sep(a,v,y)for y in EPOCHS[1:6]),float(v['phot_g_mean_mag']),v['source_id'],v['phot_variable_best_class'])for v in scene]
  inner=min((r for r,m,i,c in s),default=1.e4)
  b12=min((r for r,m,i,c in s if m<=12.),default=1.e4)
  b9=min((r for r,m,i,c in s if m<=9.),default=1.e4)
  lc=max((10**(-.4*(m-g))for r,m,i,c in s if r<=8.),default=0.)
  b15=min((m-g for r,m,i,c in s if r<=15.),default=99.)
  if b9<180. or b12<35.:flag.append('saturation')
  if b15<0. or lc>.33:flag.append('crowd')
  if inner<4. or lc>.02:notes.append('close')
  if any('ECL'in c and r<30. for r,m,i,c in s):flag.append('eb_near')
  if b12<120.:notes.append('column')
  fields[k]=dict(**x,GaiaDR3=z['GaiaDR3'],source_id=a['source_id'],TIC=z['TIC'],tmass=z['2MASS'],dr4ra=a['ra'],dr4dec=a['dec'],pmra=a['pmra'],pmdec=a['pmdec'],g=g,sepKIC=a['sep'],d34=width,ruwe4=a['ruwe'],near=inner,bright12=b12,bright9=b9,flux8=lc,dmag15=b15,var4=a['phot_variable_best_class'],teff4=u['teff_gspphot'],radius4=u['radius_gspphot'],mass4=u['mass_gspphot'],flags='+'.join(flag),notes='+'.join(notes))
 write(D/'metadata.csv',list(fields.values()));out=[]
 for x in read(D/'proposal.csv'):
  k=x['KIC'];j=x['peers'];a=fields[k];b=fields[j];y=[sep(sky[k],sky[j],epoch)for epoch in EPOCHS]
  n=sum(v==w=='1'for v,w in zip(a['quarters'],b['quarters']))
  flag=[f'{side}_{r}'for side,u in [('a',a),('b',b)]for r in u['flags'].split('+')if r]
  if min(y)<90.:flag.append('distance')
  if not n:flag.append('no_shared')
  out.append(dict(KIC=k,peer=j,minimum=min(y),maximum=max(y),shared=n,deltaKp=float(a['kepmag'])-float(b['kepmag']),flags='+'.join(flag),snotes=a['notes'],pnotes=b['notes']))
 write(D/'links.csv',out)
 print('Flagged',[(u['KIC'],u['flags'])for u in out if u['flags']])
 print('other notes',[(u['KIC'],u['snotes'],u['pnotes'])for u in out if u['snotes']or u['pnotes']])
 print('max dr3/dr4',max(u['d34']for u in fields.values()),'minimum protected',min(u['minimum']for u in out),'clean',sum(not u['flags']for u in out),'simultaneous quarters',sum(u['shared']for u in out if not u['flags']))
if __name__=='__main__' and sys.argv[1]=='index':index()
