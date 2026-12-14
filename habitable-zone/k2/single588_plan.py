"""Freeze a discovery-pixel challenge for the EPIC 212621588 event."""
from isolated_checks import assignments,BASE,PIN,PLAN,source,address,csv_bytes
from optics_plan import pin,sample,sha,stamp
import json,csv
E=212621588;C=6
OUT=BASE/str(E);DOC=OUT/'pixel_plan.json'
def freeze():
 x=next(v for v in assignments()[E,C]if v['sign']==1)
 assert x['time']>2411.29 and x['time']<2411.30
 assert sample()[E].train==(6,)and sample()[E].test==(17,)
 ids=[k for k in sample()if 6 in sample()[k].train and k!=E and k not in (212563850,212563954)]
 files=[BASE/n for n in ('checks.json','summary.csv','checks.csv','receipts.csv','peaks.csv','leaders.csv')]
 utc=json.loads(DOC.read_bytes())['utc']if DOC.is_file()else stamp()
 doc=dict(epic=E,tic=178943458,campaign=C,utc=utc,clock=x,split=PIN,files={str(f):sha(f.read_bytes())for f in files},url=address(E,C,'tpf'),
  control_count=len(ids),rule='One C6 pixel file only. Test shared channel events, PRF loss, centroid localization, aperture dependence, roll phase, flagged samples, flare contamination and sign symmetry. Compare predicted passage with on-target loss injections and quiet phase controls. Repeat with leave-out and wider apertures. The detector reset is close to apparent egress. Do not access a C17 or external measurement.')
 pin(DOC,(json.dumps(doc,indent=2)+'\n').encode());print(sha(DOC.read_bytes()))
if __name__=='__main__':freeze()
