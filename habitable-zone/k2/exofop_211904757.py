"""K2-only ExoFOP attachments, restricted to the four listed mission products."""
import subprocess
from clock_211904757 import *
from verify_211904757 import REG
from prep import get
FOP=ROOT/'exofop'
NAMES={'363116':'211904757P-ep20160806.pdf','440864':'211904757P-ep20160806.csv','753656':'211904757L-ly20180321.csv','755296':'211904757I-ly20180321.fits'}
def attachments():
 confirmed_test()
 prior=json.loads(REG.read_bytes())['catalogs']['files']
 files={u['fid']:u for u in prior if u['fid']in NAMES}
 assert set(files)==set(NAMES)
 out=[]
 for fid,name in NAMES.items():
  q=files[fid];assert q['fname']==name and 'K2'in q['fdesc']
  url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid
  path=Path('records',str(E),name)
  b=get(path,url)
  if not b or b.lstrip().startswith(b'<'):raise RuntimeError('missing attachment '+fid)
  if name.endswith('.pdf'):assert b.startswith(b'%PDF')
  elif name.endswith('.fits'):assert b.startswith(b'SIMPLE')
  else:assert b.count(b'\n')>1000
  out.append(dict(fid=fid,name=name,url=url,sha256=sha(b),size=len(b),description=q['fdesc']))
  print(fid,len(b),b[:64],flush=True)
 save(FOP/'attachments.csv',out)
def local(fid):return A/Path('records',str(E),NAMES[fid])
def review():
 p=local('363116')
 r=subprocess.run(['pdftotext','-layout',str(p),'-'],capture_output=True,check=True).stdout
 print('PDF text',len(r),r[:240],flush=True)
 with fits.open(local('755296'),memmap=False)as data:
  print([(z.name,z.data.shape if z.data is not None else None)for z in data]);print(str(data[0].header)[:600],flush=True)
if __name__=='__main__':attachments();review()
