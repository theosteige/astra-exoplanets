"""Verify discovery arrays, role splits, count, timestamps and checksum receipts."""
from scan import *
from freeze import verify
def audit_seal(root=BASE):
 assert verify(BASE)==H
 r,assign=allocation()
 u=load(BASE/'release.json')
 assert u['role']=='train'and u['sha256']==H
 t=[];raw=set();band=set();arrays=[]
 for k,v in r.items():
  rec=load(root/f'derived/{k}.json');s=assign[k]
  assert rec['allocation']==H and rec['release']==u['remote']and len(rec['sources'])==len(s)
  assert set(map(int,v['train'].split()))=={int(q['quarter'])for q in s}
  for z,w in zip(rec['sources'],s):
   assert z['checksums']>=2 and z['selected']<=z['rows']and z['DATA_REL']==25
   assert z['q']==int(w['quarter']) and w['role']=='train' and z['kic']==k
   assert z['requested']>u['confirmed_utc']and z['received']>=z['requested']and z['url'].endswith(w['key'].split('/public/')[-1])
   assert z['bytes']==int(w['expected'])and z['sha256']not in raw
   t.append(z);raw.add(z['sha256']);band.add((k,z['q']))
  arrays.append(rec)
 assert len(raw)==len(band)==sum(len(u)for u in assign.values())
 expected=[(int(w['KIC']),int(w['quarter']))for w in rows(BASE/'roles.csv.gz')if w['role']=='test']
 assert len(expected)>0 and not set(expected)&band
 audit(root)
 print('Discovery check',len(arrays),len(raw),'bytes',sum(z['bytes']for z in t),'selected',sum(z['selected']for z in t),'checks',sorted({z['checksums']for z in t}),'first/last',min(z['requested']for z in t),max(z['received']for z in t))
if __name__=='__main__':audit_seal()
