"""Verify the old receipt chain and classify only the second survey's discovery NPZs."""
from pathlib import Path
import csv,hashlib,io,gzip,json,collections,platform,sys,zlib
import numpy as np
D=Path('offload')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):
    p=Path(p)
    return json.loads(gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes())
def csvrows(path):
    p=Path(path)
    with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as fp:return list(csv.DictReader(fp))
def dump(rows,name):
    b=io.StringIO();w=csv.DictWriter(b,list(rows[0]));w.writeheader();w.writerows(rows)
    (D/name).write_bytes(gzip.compress(b.getvalue().encode(),compresslevel=6,mtime=0))
def run():
    ledger=csvrows(D/'repack_check.csv')
    assert len(ledger)==len(set(v['g']for v in ledger))==6785
    by={int(v['g']):v for v in ledger}
    assert {str(p)for p in Path('discovery').glob('*.npz')}==set(v['source']for v in ledger)
    assert sha('portable/SHA256SUMS')=='fbe56e32799c2b4985f8cf8b6ac0c7591d1f054df4a441613e74d2c524f89799'
    for f in ['split.json','roster.csv','roles.csv.gz','tables/products.csv.gz','tables/directions.csv.gz']:
        assert sha(f)==sha('portable/'+f)
    keep=collections.defaultdict(set);aux=collections.defaultdict(set)
    sealedbanks=set();sealedhashes=set()
    for f in Path('forecasts').glob('*.json'):
        q=load(f);g=q['source_id'];keep[g].add('forecast')
        assert sha(f)==sha('portable/'+str(f))==f.with_suffix('.sha256').read_text().split()[0]
        for name,h in q['hashes'].items():
            assert sha(name)==h,name
            if name.startswith('discovery/')and name.endswith('.npz'):
                keep[int(Path(name).stem)].add('forecast_input')
            if name.startswith('cross_basis/')and name.endswith('.npz'):sealedbanks.add(name)
            sealedhashes.add(h)
        for gid,r in q['detector_refs'].items():
            if r['old']:continue
            g=int(gid);keep[g].add('frozen_detector_reference')
            assert by[g]['npz_sha256']==r['npz'] and by[g]['metadata_sha256']==r['meta']
            sealedhashes.add(r['npz'])
    for f in Path('cross_basis').glob('*.npz'):
        with np.load(f,allow_pickle=False)as z:
            for k in z['ids']:
                g=int(k)
                if str(f)in sealedbanks:keep[g].add('frozen_detector_basis_member')
                else:aux[g].add('unsealed_detector_basis_member')
    for p in Path('priority').glob('*/scan.json'):keep[int(load(p)['g'])].add('priority')
    for f in Path('discovery_cuts').glob('*.json'):keep[int(load(f)['g'])].add('cutout')
    for p in Path('controls').glob('injections*.csv'):
        for r in csvrows(p):keep[int(r['g'])].add('injection_control')
    for pattern in ['detector_*','cross_detector_*','tier_detector_*','proposal_detector_*','signed_detector/*']:
        for f in Path('.').glob(pattern+'/*.json.gz'):
            q=load(f);keep[q['g']].add('diagnostic_target')
            for e in q['events']:
                for c in e['control']:
                    if int(c[0]) in by:aux[int(c[0])].add('unsealed_camera_control')
    visits=collections.defaultdict(dict)
    for row in csvrows('tables/products.csv.gz'):visits[int(row['source_id'])][row['sec']]=row
    byclass=collections.defaultdict(list);allsources=[];inputs=[];reasons=collections.Counter()
    for g,y in by.items():
        name=y['source'];f=Path(name);m=f.with_suffix('.json');doc=load(m)
        assert not f.is_symlink() and not m.is_symlink() and f.stat().st_nlink==1
        assert sha(f)==y['npz_sha256']==y['repacked_sha256'] and sha(m)==y['metadata_sha256']
        assert g==doc['source_id']and doc['received']==len(visits[g])==int(y['visits'])
        if y['npz_sha256']in sealedhashes:keep[g].add('frozen_hash')
        if int(y['partial'])or doc['skip']or y['primary_status']!='scored':keep[g].add('incomplete')
        for k,v in doc['sectors'].items():
            r=visits[g][k]
            assert r['sha256']==v['sha256'] and r['url']==v['url']and r['role']==v['role'] and int(r['size'])==v['size']
        state='keep' if keep[g] else ('unsealed_reference'if aux[g]else 'unreferenced')
        for reason in keep[g]|aux[g]:reasons[reason]+=1
        item=dict(state=state,keep_because=' '.join(sorted(keep[g])),ancillary_uses=' '.join(sorted(aux[g])),**y)
        byclass[state].append(item);allsources.append(item)
        if state=='keep':continue
        assert int(y['partial'])==0 and not doc['skip']and len(doc['ids'])==1 and doc['received']==doc['planned']
        for k,v in doc['sectors'].items():
            inputs.append(dict(state=state,g=g,tic=doc['ids'][0],sec=k,role=v['role'],cam=v['cam'],ccd=v['ccd'],url=v['url'],sha256=v['sha256'],bytes=v['size'],rows=v['n']))
    dump(allsources,'all.csv.gz');dump(inputs,'inputs.csv.gz')
    groups={}
    for cls,rows in byclass.items():
        dump(rows,cls+'.csv.gz')
        groups[cls]=dict(files=len(rows),bytes=sum(int(q['bytes'])for q in rows),allocated_bytes=sum(512*int(q['blocks_512'])for q in rows),source_files=sum(int(q['visits'])for q in rows),source_bytes=sum(int(q['source_bytes'])for q in rows))
        print(cls,groups[cls])
        if cls!='keep':
            (D/(cls+'.sha256')).write_text(''.join(r['npz_sha256']+'  '+r['source']+'\n'for r in rows))
    print(dict(reasons))
    attested=['portable/SHA256SUMS','tables/products.csv.gz','tables/directions.csv.gz','roles.csv.gz','roster.csv','split.json','acquisition.py','tars_controls.py','offload/repack_check.csv','offload/inputs.csv.gz','offload/all.csv.gz','offload/keep.csv.gz','offload/unreferenced.csv.gz','offload/unsealed_reference.csv.gz','offload/unreferenced.sha256','offload/unsealed_reference.sha256']
    result=dict(repack_profile=dict(python=sys.version.split()[0],numpy=np.__version__,zlib=zlib.ZLIB_RUNTIME_VERSION),class_counts=groups,overlap_reason_counts=dict(reasons),attested={p:sha(p)for p in attested},total_files=len(ledger))
    (D/'counts.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run()
