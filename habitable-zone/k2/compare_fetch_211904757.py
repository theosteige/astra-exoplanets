"""Download only preselected, separate control stars for instrumental diagnostics."""
from comparison_211904757 import *
EXPECTED='c7db1a5eb61ff538dff5a428eec404014464e2c2155a96e9dde4c64523622229'
PROV=DEST/'products.csv'
def members():
 assert sha(SELECTION.read_bytes())==EXPECTED
 plan=json.loads(SELECTION.read_bytes())
 assert sha(DSM.read_bytes())==plan['selected'] and sha(MASK.read_bytes())==plan['mask']
 for r in csv.DictReader(DSM.open()):
  e,c=int(r['epic']),int(r['campaign'])
  assert e!=E and c in CYCLES and float(r['min_exclusion_arcsec'])>=110.
  p=Path(f'detector/{e}_c{c}.fits')
  yield e,c,int(r['channel']),p,address(e,c,'mast')
def retrieve():
 rows=[]
 for n,(e,c,ch,p,u)in enumerate(members(),1):
  b=get(p,u)
  if not b:print('missing',e,c,flush=True);continue
  with fits.open(io.BytesIO(b),memmap=False)as h:
   a=h[0].header
   assert a['KEPLERID']==e and a['CAMPAIGN']==c and a['CHANNEL']==ch
   rows.append(dict(epic=e,campaign=c,channel=ch,n=len(h[1].data),size=len(b),url=u,sha256=sha(b)))
  if n%8==0:print(stamp(),n,flush=True)
 fixed(PROV,asbytes(rows))
 print('verified',sha(PROV.read_bytes()),len(rows),flush=True)
if __name__=='__main__':retrieve()
