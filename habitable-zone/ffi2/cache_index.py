"""Read-only inventory of first-run archive products eligible for later regeneration.
No file is removed. The rehydrator verifies original public bytes and the exact extraction.
"""
from geography import *
from acquisition import parse_tglc,hashed,session,urls
from collections import Counter
from urllib.parse import urlparse
from types import SimpleNamespace
import gzip,io,sys
OUT=Path('cache_inventory')
def byte(p):
    return p.stat().st_blocks*512
def protected():
    reasons={}
    def add(g,n):reasons.setdefault(int(g),set()).add(n)
    for f in (F/'predictions').glob('*.json'):
        if f.stem.isdigit():add(f.stem,'forecast')
    for f in (F/'heldout').glob('*_s*.npz'):add(f.stem.split('_')[0],'test')
    for r in csv.DictReader(open(F/'cohort.csv')):
        if r['control']:add(r['source_id'],'control')
    for f in (F/'neighbors').glob('*.json'):
        for j in f.stem.split('.')[:2]:
            if j.isdigit():add(j,'neighbor')
    for f in (F/'priority').glob('*/scan.json'):
        for term in read(f)['terms']:
            if term.isdigit()and len(term)>=15:add(term,'priority')
    for d,key in [(F/'basis','sources'),(Path('cameras'),'ids')]:
        for f in d.glob('*.npz'):
            with np.load(f)as h:
                for g in h[key].tolist():add(g,'ffi2_camera'if key=='ids'else'ffi_camera')
    return reasons
def index():
    OUT.mkdir(exist_ok=True)
    reasons=protected()
    expected={q['source_id']:q for f in [F/f'{name}_inventory.csv'for name in ['training','supplement','continuation','frontier']]for q in csv.DictReader(open(f))}
    assert len(expected)==3680
    print('Protected by reason',Counter(r for x in reasons.values()for r in x),flush=True)
    table=[];size=Counter();N=Counter();urls_out=[]
    for sid,v in sorted(expected.items(),key=lambda z:int(z[1]['seq'])):
        g=int(sid);p=F/f'train/{g}.npz';meta=p.with_suffix('.json')
        input=read(meta);h=sha(p);m=sha(meta)
        assert sha(meta)==v['meta_sha256'] and h==v['npz_sha256']==input['extraction_sha256']
        assert input['source_id']==g and len(input['sectors'])==int(v['n'])
        if not input['sectors']:reasons.setdefault(g,set()).add('empty')
        for s,e in input['sectors'].items():
            d=e['header'];assert int(d['GAIADR3'])==g and int(d['SECTOR'])==int(s)and int(s)<=55
            assert e['url']in urls(g,int(s),d['CAMERA'],d['CCD'],0,'D')
            assert len(e['sha256'])==64
            urls_out.append(dict(source_id=sid,s=int(s),url=e['url'],bytes=e['size'],sha256=e['sha256']))
        with np.load(p)as fp:assert list(fp.files)==list(input['sectors'])
        role='preserve'if g in reasons else'past_extraction'
        info=dict(source_id=g,role=role,reasons=' '.join(sorted(reasons.get(g,[]))),file=p.as_posix(),disk=byte(p),received=len(input['sectors']),missing=len(input['fail']),meta_sha256=m,sha256=h)
        table.append(info);size[role]+=byte(p);N[role]+=1
    assert len([x for x in table if 'forecast'in x['reasons']])==19
    print('N',N,'volume MiB',{k:round(v/2**20,1)for k,v in size.items()},'source files',len(urls_out))
    for key,items in [('train',table),('public',urls_out)]:
        f=OUT/(key+'.csv.gz')
        payload=io.StringIO();writer=csv.DictWriter(payload,fieldnames=list(items[0]));writer.writeheader();writer.writerows(items)
        f.write_bytes(gzip.compress(payload.getvalue().encode(),compresslevel=6,mtime=0));print(f,sha(f),flush=True)
    stats=dict(utc=utc(),indexed=len(table),public_fits=len(urls_out),sizes=size,counts=N,sha256={p.name:sha(p)for p in sorted(OUT.glob('*.csv.gz'))})
    (OUT/'index.json').write_text(json.dumps(stats,indent=1)+'\n')
def rehydrate(source,out=None):
    ref=read(OUT/'index.json')
    f=OUT/'train.csv.gz';assert sha(f)==ref['sha256'][f.name]
    with gzip.open(f,'rt')as fp:entry=next(v for v in csv.DictReader(fp)if v['source_id']==str(source))
    assert entry['role']=='past_extraction'
    meta=Path(entry['file']).with_suffix('.json');assert sha(meta)==entry['meta_sha256']
    q=read(meta);products={};proof=[]
    for s,e in q['sectors'].items():
        h=e['header'];p=SimpleNamespace(ra=h['RA_OBJ'],dec=h['DEC_OBJ'])
        args=(source,int(s),h['CAMERA'],h['CCD'])
        errors=[]
        for u in urls(*args,0,'D'):
            try:
                res=session().get(u,timeout=(8,35));res.raise_for_status()
                assert hashed(res.content)==e['sha256']
                ar,hdr=parse_tglc(res.content,*args,p)
                products[s]=ar;proof.append(dict(s=int(s),url=u,sha256=hashed(res.content),utc=utc(),errors=errors));break
            except Exception as er:errors.append(str(er)[:135])
        if s not in products:raise RuntimeError((s,errors))
    z=io.BytesIO();np.savez_compressed(z,**products)
    b=z.getvalue();assert hashed(b)==entry['sha256']
    receipt=dict(source=source,sector_proof=proof,sha256=hashed(b),size=len(b))
    if out:
        dest=Path(out)/f'{source}.npz';dest.parent.mkdir(parents=True,exist_ok=True)
        with open(dest,'xb')as h:h.write(b)
    (OUT/f'{source}.recovery.json').write_text(json.dumps(receipt,indent=1)+'\n')
    print('REGENERATED',source,len(proof),len(b),hashed(b),flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:index()
    else:rehydrate(int(sys.argv[1]),*sys.argv[2:])
