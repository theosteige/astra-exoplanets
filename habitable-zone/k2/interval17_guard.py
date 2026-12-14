"""Offline metadata and release boundaries for an exploratory two-star campaign 17 test."""
from pathlib import Path
from datetime import datetime
import csv,hashlib,gzip,math,io,json,sys,re
from functools import lru_cache
D=Path('design');A=Path('archive');OLD=D/'compacts';F=Path('findings/compacts');R=D/'interval17';S=Path('findings/interval17')
HIST=Path('findings/isolated/212621588');EARLY=HIST/'c17';C5=D/'twovisit'
TARGET=(212596094,212790999)
POSITIVES=((211331236,5),(211579112,5),(211916756,5),(212072539,5),(212072539,18),(212154564,5),(212154564,18))
NEVER=(212563850,212563954,212621588)
INPUTS={
 EARLY/'receipts.csv':'d509ce40b5b37f92b17c5f786e1e1093bab0c99c4c8aa9d491efa2bf7b4b93b2',
 EARLY/'observing_record.json':'25cefb661e28d41547c62b941626d42afa9cb492a7a6104adaa66e23e1d65e43',
 HIST/'test_design/shared.csv':'7a66bd6b48e5356b4bb3fbba74d79f57d9b28598598211248eb4d7ff7704b382',
 C5/'products.csv':'f63f2088a604b84d0900040a472dad5a7b83ce94940b16d3d053a17a9a2eb2a7',
 F/'sha256.json':'e30810649bb0dade29f1e00f39da38bd913587a96d3df0615fe18925b2819f7f',
 OLD/'registration.json':'7fa263d33dc4d412a6fb8d1190dae65cbecdbae7c1983838ec2fd58c1cf695f9',
 Path('findings/compacts_c6_status/sha256.json'):'aadf071a6fbc341c34b78b21b9a3dd687135e0a76a8bb698943bb290c71c6705',
}
OUTSIDE=('outer/pairir/stars.csv','ttv/remnant/proposal.csv','ttv/remnant/field_guard.csv','ttv/fallback/pairs.csv')
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(p):return sha(Path(p).read_bytes())
def blob(d):return (json.dumps(d,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
def pin(p,b):
    p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists():
        if p.read_bytes()!=b: raise RuntimeError('Would change '+str(p))
    else:p.write_bytes(b)
def rows(p):
    stream=gzip.open(p,'rt')if str(p).endswith('.gz')else open(p)
    with stream:return list(csv.DictReader(stream))
def write(p,d):
    f=io.StringIO();a=csv.DictWriter(f,list(d[0]),lineterminator='\n');a.writeheader();a.writerows(d)
    pin(p,f.getvalue().encode())
def position(d):
    return float(d['ra']),float(d['dec']),float(d.get('pmra')or 0.),float(d.get('pmdec')or 0.)
def sep(p,q):
    x,y,l,m=p;a,b,c,d=q
    cos=math.cos(math.radians(b));cy=math.cos(math.radians(y))
    # Conservative great-circle lower bound from the fixed position minus the
    # combined 31-year path lengths. Allow 5" for unknown PM on older EPIC rows.
    h=math.sin(math.radians((y-b)*.5))**2+cos*cy*math.sin(math.radians((x-a)*.5))**2
    return max(0.,math.degrees(2.*math.asin(math.sqrt(min(1.,h))))*3600.
        -.031*(math.hypot(l,m)+math.hypot(c,d))-5.*((l==m==0)+(c==d==0)))
@lru_cache(None)
def inputdir():
    d={k['epic']:k for k in rows(D/'sample.csv')};a={k['epic']:k for k in rows(D/'stellar.csv')}
    assert len(d)==len(a)==5156
    return d,a
@lru_cache(None)
def grid(epic):
    d,a=inputdir();v=d[epic];h=a[epic]
    r=float(h.get('ra')or v['ra']);w=float(h.get('dec')or v['dec'])
    pmr=float(h.get('pmRA')or 0.);pmw=float(h.get('pmDEC')or 0.)
    pairs=[(float(v['ra']),float(v['dec']))]+[(r+(t-2000.)*pmr/(3.6e6*math.cos(math.radians(w))),w+(t-2000.)*pmw/3.6e6)
      for t in (1998.5,2000,2015,2016,2017.5,2019,2027,2029)]
    return [(math.cos(math.radians(y))*math.cos(math.radians(x)),math.cos(math.radians(y))*math.sin(math.radians(x)),math.sin(math.radians(y)))for x,y in pairs]
def projected_nearest(e,other):
    u=grid(e)
    d,k=min((min(math.dist(p,b)for b in grid(q['epic'])for p in u),q['epic'])for q in other)
    return 7200.*math.degrees(math.asin(d/2.)),k
def extra():
    q=[];meta={}
    for a in OUTSIDE:
        p=Path('..')/a;meta[a]=digest(p)
        for k,z in enumerate(rows(p)):
            m=z.get('ra16')and z.get('dec16')
            q.append(dict(label=a,row=k,ra=z['ra16']if m else z['ra'],dec=z['dec16']if m else z['dec'],
                pmra=z.get('pmra',''),pmdec=z.get('pmdec',''),Gaia=z.get('source_id',z.get('GaiaDR3','')),tid=z.get('tic','')))
    write(R/'additional.csv',q);pin(R/'additional.json',blob(meta))
def prior():
    # Local filenames only. Never read arbitrary receipts or request any measurement.
    z=[]
    for p in sorted(A.rglob('*')):
        if not any(str(e) in str(p)for e in TARGET):continue
        if not p.is_file():continue
        assert not re.search('(?:_c?|ever|mast)17[._]',str(p)),p
        z.append(str(p))
    pin(R/'prior_names.json',blob(z))
def fixed(d,k,i):
    a=[x for x in d if int(x[k])==i]
    if len(a)!=1:raise RuntimeError(str(i)+' identity')
    return a[0]
def nominal():
    v=rows(OLD/'sample.csv');p=rows(OLD/'footprints/members.csv')
    groups=[a for a in p if int(a['center'])in TARGET]
    assert len(v)==22 and len(groups)==4
    for e in TARGET:
        q=fixed(v,'epic',e);s=fixed(p,'epic',e)
        assert s['primary']==s['group_clear']=='True'and q['train']=='6'and q['test']=='17'and q['external_use']=='forbidden'
        assert s['tid']==q['tid']and s['Gaia']==q['Gaia']and s['tm_name']==q['tm_name']
        assert sum(int(k['center'])==e for k in groups)==2
    return groups
@lru_cache(None)
def controls():
    for k,h in INPUTS.items():
        if digest(k)!=h:raise RuntimeError('Original input changed '+str(k))
    u=json.loads((EARLY/'observing_record.json').read_bytes())
    x=rows(HIST/'test_design/shared.csv');assert len(x)==len({k['epic']for k in x})==54
    rec=[a for a in rows(EARLY/'receipts.csv')if int(a['epic'])not in NEVER]
    assert len(rec)==162 and len(u['retrievals'])==165
    for j in rec:
        e=int(j['epic']);assert e not in TARGET+NEVER
        c=[a for a in u['retrievals']if a['epic']==e and a['product']==j['product']]
        assert len(c)==1 and j['sha256']==c[0]['sha256']and c[0]['status']==j['status']=='ok'
        assert c[0]['role']in ('shared','additional') and u['seal']==j['seal']
        assert c[0]['utc']<'2026-12-14T02:03:00' and c[0]['utc']>'2026-12-14T02:00:32'
        assert (fixed(x,'epic',e)['shared']=='True')==(c[0]['role']=='shared')
    for a in x:
        assert {h['product']for h in rec if h['epic']==a['epic']}=={'mission','FCOR','K2SFF'}
    pos=[u for u in rows(C5/'products.csv')if u['role']=='control']
    assert tuple(sorted((int(a['epic']),int(a['campaign']))for a in pos))==POSITIVES
    return x,rec,pos
def clearance():
    # Compacts already applied all preceding archive masks to both directions
    # of every associated group. Recheck the return cache, compare the four
    # group members with all newer static masks, and screen all analogs.
    x,rec,pos=controls();gs=nominal()
    v=rows(OLD/'audit/returns.csv.gz');prior_names=json.loads((R/'prior_names.json').read_bytes())
    assert all(not re.search('(?:_c?|ever|mast)17[._]',p)for p in prior_names)
    g=rows(R/'additional.csv');assert {a['label']for a in g}==set(OUTSIDE)
    a=rows(OLD/'audit/member.csv.gz');assert len(a)==177
    other=[w for w in rows(D/'sample.csv')if '17'in w['all'].split()]
    assert len(other)==2289 and all(w['train']=='6'and w['test']=='17'for w in other)
    def nearest(y,b):
        p=position(y)
        return min((sep(p,position(r)),r.get('epic')or (r['label']+'/'+r['row'])) for r in b)
    m=[]
    for row in gs:
        e=int(row['epic'])
        assert row['group_clear']=='True'and row['test']=='17'and row['train']=='6'
        for k,b in [('prior_late',v),('new',g),('other_primaries',[h for h in other if h['epic']not in {w['epic']for w in gs}]),
            ('other_pair',[w for w in gs if w['center']!=row['center']]),('previous_C17_comparisons',x)]:
            pre,early=nearest(row,b)
            z,i=projected_nearest(row['epic'],b)if k=='other_primaries'else (pre,early)
            assert z>405 and not any(row['tid']==w.get('tid')or row['Gaia']==w.get('Gaia')for w in b),(e,k,z,i)
            m.append(dict(epic=e,role='target'if e in TARGET else 'excluded_peer',against=k,n=len(b),nearest=i,min_arcsec=round(z,3),padded_arcsec=round(pre,3),padded_neighbor=early))
    write(R/'group_guard.csv',m)
    aux=[]
    c=rows(C5/'controls.csv')
    for row in x+c:
        e=int(row['epic']);is17=e in {int(r['epic'])for r in x}
        if is17:
            assert fixed(v,'epic',e)['reasons']=='17_cache_single588_test'
        assert e not in TARGET+NEVER
        z,i=nearest(row,other);r,j=nearest(row,g);h,k=nearest(row,gs)
        permitted=min(z,r,h)>405. and not any(row['tid']==w.get('tid')for w in g+other)
        aux.append(dict(epic=e,tid=row['tid'],role=('analog'if is17 else 'positive'),shared=row.get('shared',''),kp=row.get('kp',''),
            k2_nearest=i,k2_limit=round(z,3),new_nearest=j,new_limit=round(r,3),group_nearest=k,group_limit=round(h,3),include=permitted))
        if not is17:assert permitted
    write(R/'comparisons.csv',aux)
    print('roles',len(aux),'included',sum(t['include']for t in aux),'excluded',[w['epic']for w in aux if not w['include']])
    print('minimum',min(t['min_arcsec']for t in m),min(t['group_limit']for t in aux if t['role']=='analog'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    if '--capture'in sys.argv:extra();prior()
    clearance()
