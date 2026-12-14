"""Verify eligible TGLC archive and original digests. No new measurements."""
from restore import *
def verify(root,include_original=True):
 inventory=json.loads((D/'inventory.json').read_text());t,a=ledger();meta=[];total=source=0
 for g,r in t.items():
  p=root/'train'/(g+'.npz');m=p.with_suffix('.json');b=m.read_bytes();assert sha(b)==r['meta_sha256']
  info=json.loads(b);assert str(info['source_id'])==g and info['extraction_sha256']==r['sha256']and not info['fail']
  assert list(info['sectors'])==list(a[g])
  for sec,x in a[g].items():
   v=info['sectors'][sec];assert int(x['bytes'])==v['size'] and x['sha256']==v['sha256']and x['url']==v['url']
   assert str(v['header']['GAIADR3'])==g and int(sec)==v['header']['SECTOR']
   source+=int(x['bytes'])
  if not include_original:
   assert not p.exists()
   continue
  raw=p.read_bytes();s=p.stat()
  assert p.resolve()==p and not p.is_symlink()and s.st_nlink==1 and s.st_ino==int(r['ino'])
  assert sha(raw)==r['sha256'] and len(raw)==int(r['bytes'])
  with np.load(io.BytesIO(raw),allow_pickle=False)as h:
   assert h.files==list(a[g])
   columns={x:h[x]for x in h.files}
  assert all(y.dtype.names==('t','a','p','f')for y in columns.values())
  buf=io.BytesIO();np.savez_compressed(buf,**columns)
  assert buf.getvalue()==raw
  total+=len(raw)
 for group in ['second_only','older_unspecified_bank']:
  q=[v for v in t.values()if group==v['scope']]
  print(group,'targets',len(q),'visits',sum(int(x['received'])for x in q),'bytes',sum(int(x['bytes'])for x in q),'allocated',sum(int(x['allocated'])for x in q),flush=True)
 print('All products',len(t),'repacked',include_original,'NPZ bytes',total,'raw FITS bytes identified',source,flush=True)
def demo():
 t,a=ledger();out=json.loads((D/'demo.json').read_text());n=m=0
 for x in out:
  g=x['id'];r=t[g];assert x['product']==r['sha256']and x['size']==int(r['bytes'])
  assert len(x['visits'])==int(r['received'])
  for u in x['visits']:
   v=a[g][u['s']];assert v['sha256']==u['sha256'] and int(v['bytes'])==u['bytes']and v['url'].split('/tglc/')[1]==u['url'].split('/tglc/')[1]
   n+=1;m+=u['bytes']
 print('Byte-identical regeneration receipts',len(out),n,m,flush=True)
if __name__=='__main__':
 if sys.argv[1:]==['before']:verify(D.parent.parent/'ffi')
 elif sys.argv[1:]==['after']:verify(D.parent.parent/'ffi',False)
 else:assert sys.argv[1:]in ([],['demo'])
 demo()
