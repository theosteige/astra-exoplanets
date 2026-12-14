"""Metadata-only preselection for a Kepler search of quarterly campaign fields.
Run from ttv. All actual FITS remain untouched until a second-stage allocation.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ridge'))
from photo_q import *
from census3 import readg
import os,json,hashlib,re
O=Path('short');OLD=Path(os.environ['OLD'])
def hashf(q):return hashlib.sha256(q.read_bytes()).hexdigest()
def refs():
 p=pd.read_csv(FIRST);q=pd.read_csv(FIRST.parent.parent/'temper/roster.csv.gz')
 a=set(p.KIC)|set(q.KIC);ids=set(a)
 roster=['sample.csv','singles/roster.csv','frontier/roster.csv','bonus/roster.csv','side/roster.csv']
 entries={str(k):hashf(Path(k))for k in [FIRST,FIRST.parent.parent/'temper/roster.csv.gz',*roster]}
 for name in roster:
  f=pd.read_csv(name);ids.update(f.KIC.dropna().astype(int))
  if 'donor'in f:ids.update(f.donor.dropna().astype(int))
 old={int(k.name)for k in (OLD/'data/kepler').iterdir()if k.name.isdigit()};assert old==set(EARLY)
 ids.update(old);entries['OLD/data/kepler/keys']=sorted(old)
 # Record only filenames, no observation contents or individual measured values.
 for base in ['kepler_cache','kepler_fit','kepler_reserved','kepler_scan','temper_cache','temper_results','temper_review','temper_reserved']:
  files=[q for q in (Path('..')/base).rglob('*')if q.is_file()];src=set()
  for key in files:
   for component in key.relative_to(Path('..')/base).parts:
    match=re.match(r'^(?:kplr)?(\d{5,10})(?:[_.-]|$)',component)
    if match:src.add(int(match[1]))
  entries['PROJECT/'+base]=dict(files=len(files),kics=len(src),extras=sorted(src-ids),digest=hashlib.sha256(str(sorted(src)).encode()).hexdigest());ids.update(src)
 return entries,ids
def shortlist():
 m=refine();entries,ids=refs();k=readcat('ks.csv.gz');r=k[k.kepid.isin(ids)]
 sep=2*np.arcsin(cKDTree(xyz(r.ra,r.dec)).query(xyz(m.ra,m.dec))[0]/2)*206264.806
 m['kicguard']=sep;assert not set(m.KIC)&ids
 m=m[m.kicguard>120.].copy()
 mm=readg().rename(columns={'_RA':'gaia_ra','_DE':'gaia_dec'})
 m=m.merge(mm[['KIC','GaiaDR3','TIC','2MASS','Gmag','BP-RP','gaia_ra','gaia_dec']],on='KIC',how='left',validate='1:1')
 print('flagged',m[m.GaiaDR3.isna()].KIC.to_list())
 print('near already queried',len(m),m.tess_near.min(),m.kicguard.min())
 print('extra KICs',[(n,x['kics'],len(x['extras']))for n,x in entries.items()if isinstance(x,dict)])
 cols='KIC TIC GaiaDR3 2MASS ra dec gaia_ra gaia_dec kepmag Gmag BP-RP tm_designation teff radius mass T R M L P Run Out End nq mask ti nknown npublished rrmscdpp03p0 dutycycle dataspan testp sn1 sn geo cover priority tess_near kicguard'.split()
 m[cols].to_csv(O/'metadata.csv',index=False,float_format='%.12g')
 (O/'prior_kics.json').write_text(json.dumps(entries,indent=1)+'\n')
if __name__=='__main__':shortlist()
