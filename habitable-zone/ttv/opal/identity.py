"""Collect aggregate cross-identifications, astrometry and nearby source lists."""
from survey_metadata import *
from collections import Counter
import math,sys,os
K=D.parent.parent/'refs/kepler'
def read(p):
 a=gzip.decompress(p.read_bytes())if p.name.endswith('.gz')else p.read_bytes()
 if p.parent==K:
  assert digest(a)==json.loads(Path(str(p)+'.meta').read_text())['sha256']
 x=a.decode('utf-8-sig')
 if '.tsv'in p.name:
  lines=[v for v in x.splitlines()if v.strip()and not v.startswith('#')]
  return [{k:(v or '').strip()for k,v in row.items()}for row in csv.DictReader([lines[0]]+lines[3:],delimiter='\t')]
 return list(csv.DictReader(io.StringIO(x)))
def write(p,out):
 with p.open('w')as f:
  q=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in out for k in r)));q.writeheader();q.writerows(out)
def tap(tag,sql,cap=6_000_000):
 n='static/'+tag+'.csv'
 b=fetch(n,'https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap)
 if b:
  assert b.lstrip()[0:1]!=b'<'
  return read(D/n)
def pairlist():
 v=[t for t in read(D/'preflight.csv')if t['suitable']=='True']
 ids={x['KIC']for x in v}|{i for x in v for i in x['prior'].split()}
 meta=[]
 for r in read(K/'ks.csv.gz'):
  if r['kepid']not in ids:continue
  meta.append(dict(KIC=r['kepid'],science=int(any(z['KIC']==r['kepid']for z in v)),ra=r['ra'],dec=r['dec'],kepmag=r['kepmag'],quarters=r['st_quarters'],tm=r['tm_designation']))
 assert {q['KIC']for q in meta}==ids
 write(D/'pairs.csv',meta)
 print('sites',len(meta),'proposals',len(v),'matched guards',len(ids)-len(v))
 return meta
def basic(meta):
 cols='KIC,GaiaDR3,TIC,2MASS,plxc,e_plxc,Gmag,BP-RP,G0MAG,BP-RP0,e_G0MAG,e_BP-RP0,ExtA0,FlagCMD,ProbCMD,FlQualcuts,RUWE,FlRUWE,FlRVvar,FlNSS,FlEBKepler,FlEBGaia,FlGaiaVarBin,FlWDS,FlBinUnion,FlPhotVar,PhotVClass,_RA,_DE'
 args={'-source':'J/A+A/696/A243/tablea1','-out':cols,'-out.max':250,'KIC':','.join(v['KIC']for v in meta)}
 n='static/cross.tsv';b=fetch(n,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',args,cap=400000)
 if not b or b'#ERROR'in b:return
 rows=read(D/n)
 print('identities',len(rows),'of',len(meta),set(v['KIC']for v in meta)-set(x['KIC']for x in rows))
 assert len({x['KIC']for x in rows})==len(rows)
def gaia(meta):
 out={}
 # A 40 arcsec aperture census plus a wider bright-source and column contamination census.
 for i in range(0,len(meta),8):
  batch=meta[i:i+8]
  field=lambda s,r:f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{s['ra']},{s['dec']},{r}))"
  where=' OR '.join('('+field(s,.013)+' OR (phot_g_mean_mag<13 AND '+field(s,.07)+'))'for s in batch)
  columns='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
  q=tap('field'+str(i),f'SELECT TOP 7000 {columns} FROM gaiadr4.gaia_source WHERE '+where)
  if not q:continue
  assert len(q)<7000
  for z in batch:
   target=[]
   for a in q:
    if not a['phot_g_mean_mag']:continue
    dt=2000.-float(a['ref_epoch'])
    x=(float(a['ra'])-float(z['ra']))*3600*math.cos(math.radians(float(a['dec'])))+float(a['pmra']or 0.)*dt/1000.
    y=(float(a['dec'])-float(z['dec']))*3600+float(a['pmdec']or 0.)*dt/1000.
    sep=math.hypot(x,y)
    if sep<40. or (sep<230. and float(a['phot_g_mean_mag'])<13.):target.append(dict(**a,sep=sep))
   out[z['KIC']]=sorted(target,key=lambda a:a['sep'])
 save(D/'cones.json',out)
 print('cones',len(out),'of',len(meta))
if __name__=='__main__':
 assert sys.argv[1]in ['basic','gaia','pairlist']
 (D/'static').mkdir(exist_ok=True)
 if sys.argv[1]=='basic':basic(read(D/'pairs.csv'))
 elif sys.argv[1]=='gaia':gaia(read(D/'pairs.csv'))
 else:pairlist()
