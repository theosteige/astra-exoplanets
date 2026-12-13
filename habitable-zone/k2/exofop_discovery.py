"""Inspect only the two same-campaign C5 K2phot files predating the reserved campaign."""
from prep import get
from acquire import A,json,sample
def originals():
 e=211756629;r=sample()[e];assert r.train==(5,18)and r.test==(16,)
 root=f'records/{e}';a=json.loads((A/root/'fop.raw').read_text())
 expected={'448551':'211756629P-ep20160806.csv','347087':'211756629P-ep20160806.pdf'}
 for item in a['files']:
  fid=item['fid']
  if fid not in expected:continue
  assert item['fname']==expected[fid]and item['fdate']<'2017'and 'k2phot'in item['fdesc']
  url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid
  b=get(root+'/'+expected[fid],url)
  if not b or b.lstrip().startswith(b'<'):raise ValueError(f'file {fid} unavailable')
  print(fid,len(b),b[:45]if fid=='448551'else b[:5],flush=True)
if __name__=='__main__':originals()
