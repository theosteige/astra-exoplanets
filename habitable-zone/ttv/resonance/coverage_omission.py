"""Document the limited intervention on an empty duration band. No change to the signed files."""
from freeze import *
OMISSION="""  if np.all(w==0.)and np.all(z==0.):
   print('empty map',k,h,a,b,'no trial for this band',flush=True)
   continue
"""
LINE="  assert np.isfinite(z).all()and np.isfinite(w).all()and np.any(w>0.)\n"
def check(write=False):
 v=verify();orig=(D/'scan.py').read_text();assert orig.count(LINE)==1
 corrected=orig.replace(LINE,OMISSION+LINE)
 if write:
  with (D/'zero_safe.py').open('x')as f:f.write(corrected)
 assert corrected==(D/'zero_safe.py').read_text()
 text=(D/'failed_first.log').read_text();assert 'AssertionError'in text and LINE.strip()in text
 note=D/'omit_only.json'
 if write:save(note,dict(issued=datetime.datetime.now(datetime.timezone.utc).isoformat(),allocation=v,original=digest(D/'scan.py'),revised=digest(D/'zero_safe.py'),amendment=digest(D/'coverage_omission.py'),error=digest(D/'failed_first.log'),qualifier='Discovery-only recovery, no new data. Applies only to exact all-zero maps. No threshold or sign change. Original scan had an unnecessary requirement that all trial durations have some support.',first_failure=6423922,widths_h=[3.85,5.39],support=[0,0]))
 m=load(note);assert all(m[key]==digest(D/p)for key,p in [('original','scan.py'),('revised','zero_safe.py'),('amendment','coverage_omission.py'),('error','failed_first.log')])
 print('Discovery amendment',digest(note),len(OMISSION.splitlines()),'added lines',m['issued'])
if __name__=='__main__':check(sys.argv[1:]==['issue'])
