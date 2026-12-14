"""Standard-library verification of science roles and historical controls. No network."""
from lookup import *
from collections import Counter,defaultdict
def read(p):return json.loads(p.read_text())
def entries():
 files='PLAN.md roster.csv roles.csv.gz inherited.json provenance.json prior.json guard_extra.json drops.json clean.csv controls/index.json lookup.py selection.py protect.py allocate.py freeze.py collect.py alias_rows.zip'.split()
 for v in read(D/'controls/index.json'):
  for ext in ('.json','.npz'):files.append('controls/'+v['star']['source_id']+ext)
 return sorted(files)
def check():
 import zipfile
 stars=table(D/'roster.csv');visits=table(D/'roles.csv.gz');guards=read(D/'guard_extra.json');before=read(D/'inherited.json')
 assert __debug__ and len(stars)==200 and len(visits)==3454
 assert Counter(r['tier']for r in stars)==dict(FFI_only=195,**{'2min_listing':5})
 for col in ('source_id','tic','priority','name_2mass'):assert len({r[col]for r in stars})==len(stars)
 assert set(r['rank']for r in stars)=={str(j)for j in range(1,201)}
 prior=read(D/'prior.json');line=read(D/'provenance.json')
 assert len(line['alias_hashes'])==420 and len(guards['nearest'])==420 and len(table(D/'clean.csv'))==267
 assert len(read(D/'drops.json'))==153 and len(before)>=50
 assert Counter(v['role']for v in visits)==dict(discovery=1891,reserve=1563)
 sites=defaultdict(list)
 for v in visits:
  assert v['role']in('discovery','reserve')and v['archive']==('TGLC'if v['role']=='discovery'else 'sealed')
  assert 1<=int(v['sec'])<=(55 if v['role']=='discovery'else 111)
  assert 1<=int(v['cam'])<=4 and 1<=int(v['ccd'])<=4
  sites[v['source_id']].append(v)
 assert len(sites)==200 and len(set((v['source_id'],v['sec'])for v in visits))==3454
 with zipfile.ZipFile(D/'alias_rows.zip')as z:
  assert len(z.namelist())==len(line['alias_hashes']) and set(z.namelist())==set(line['alias_hashes'])
  for n,h in line['alias_hashes'].items():assert sha(z.read(n))==h
  for st in stars:
   g=st['source_id'];t=st['tic'];row=sites[g];j=int(st['priority']);h=st['receipt_sha']
   assert str(j)not in read(D/'drops.json') and j not in guards['disallowed']
   assert line['alias_hashes'][g+'.json']==h
   cat=json.loads(z.read(g+'.json'))
   assert cat['id']==g and len(cat['matches'])==1 and cat['matches'][0]['GAIA']==g
   assert int(t)==cat['matches'][0]['ID']and st['name_2mass']==cat['matches'][0]['TWOMASS']
   assert not prior['hits'][g]and prior['terms'][g]==[g,t,st['name_2mass']]
   assert float(st['tic_sep'])<=2. and float(st['other_32'])<=.3
   assert min(float(st[k])for k in ('guard','extra','mutual'))>315 and guards['nearest'][j-1]>315
   assert .08<float(st['rad'])<=.55 and 2600.<=float(st['teff'])<=3900 and 0.<float(st['p_venus'])<float(st['p_mars'])
   assert set(v['rank']for v in row)=={st['rank']}and set(v['tic']for v in row)=={t}
   d=[int(v['sec'])for v in row if v['role']=='discovery'];r=[int(v['sec'])for v in row if v['role']=='reserve']
   assert 2<=len(d)==int(st['dn']) and 2<=len(r)==int(st['hn'])+int(st['n111'])
   assert max(d)<min(r)
   listing=list(map(int,st['short_sectors'].split()))
   assert listing==guards['past_short'].get(t,[])and bool(listing)==(st['tier']=='2min_listing')
   assert all((v['listed2']=='True')==(int(v['sec'])in listing)for v in row)
 controls=read(D/'controls/index.json');assert len(controls)==6 and sum(len(a['visits'])for a in controls)==62
 for co in controls:
  g=co['star']['source_id'];assert g not in sites and co['name']and co['P']>0
  f=D/'controls'/(g+'.json');a=read(f)
  assert digest(f.with_suffix('.npz'))==a['extraction_sha256']
  assert set(co['visits'])==set(a['sectors'])
  for n,v in co['visits'].items():assert int(n)<=55 and v['sha256']==a['sectors'][n]['sha256']
 return stars,visits
def seal():
 import zipfile
 assert __debug__ and all(not (D/n).exists()for n in ('release.json','discovery','allocation.json','allocation.sha256','forecasts','reserve'))
 with zipfile.ZipFile(D/'alias_rows.zip','x')as z:
  for p in sorted((D/'aliases').glob('*.json')):
   info=zipfile.ZipInfo(p.name,(2026,12,14,0,0,0));info.external_attr=0o644<<16
   z.writestr(info,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
 check()
 items={n:digest(D/n)for n in entries()}
 cap=dict(utc=stamp(),scope='200 prospective directions, TGLC discovery sectors only, no assigned reserves',training=1891,reserve=1563,controls='Retrospective TGLC only. No new access.',sealed=items)
 p=D/'allocation.json';write(p,cap)
 (D/'allocation.sha256').write_text(digest(p)+'  allocation.json\n')
def verify():
 p=D/'allocation.json';h=digest(p);a=read(p)
 assert __debug__ and (D/'allocation.sha256').read_text()==h+'  allocation.json\n'
 assert set(a['sealed'])==set(entries())
 for k,v in a['sealed'].items():assert digest(D/k)==v,k
 check()
 return h
if __name__=='__main__':
 if sys.argv[1:]==['--create']:seal()
 print('OK',verify(),len(entries()))
