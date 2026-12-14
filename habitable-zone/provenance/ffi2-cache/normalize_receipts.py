"""Make only unsigned path keys portable and verify every sealed byte remains unchanged."""
from pathlib import Path
import json,hashlib,gzip,collections,csv,os,re
root=Path('portable');audit=Path('offload')
def sha(raw):return hashlib.sha256(raw).hexdigest()
def digest(path):return sha(path.read_bytes())
def load(path):return json.loads(path.read_text())
def run():
    manifest=root/'SHA256SUMS';old=digest(manifest)
    assert old=='e4d77bb59c31bae05999c436ec1fb63d7255a45abdc23914d6ca20287e56ab26',old
    inventory={p:h for h,p in (x.split('  ',1)for x in manifest.read_text().splitlines())}
    assert set(inventory)=={str(p.relative_to(root))for p in root.rglob('*')if p.is_file()and p!=manifest}
    assert all(digest(root/k)==v for k,v in inventory.items())
    protected=collections.defaultdict(list)
    for record in [root/'split.json',*sorted(root.glob('forecasts/*.json'))]:
        assert digest(record)==record.with_suffix('.sha256').read_text().split()[0]
        q=load(record)
        for n,h in q.get('hashes',q.get('sha256',{})).items():
            if n in inventory:
                assert inventory[n]==h,n
                protected[n].append(str(record.relative_to(root)))
    origin=Path(os.environ['OLD']).as_posix().encode();tag=b'{ARCHIVE_ROOT}'
    assert origin.startswith(b'/Users/') and origin.endswith(b'/exoplanet')
    old_ledger=(root/'prior_ledger.csv').read_bytes();ledger=old_ledger
    changes={};mapping=[];oldhashes={}
    for rel,h in sorted(inventory.items()):
        p=root/rel;b=p.read_bytes();expanded=gzip.decompress(b)if p.suffix=='.gz'else b
        if b'/Users/'not in expanded:continue
        assert expanded.count(b'/Users/')==expanded.count(origin)
        if rel in protected:
            mapping.append([rel,'frozen',h,h,expanded.count(origin),' '.join(protected[rel])]);continue
        assert p.name=='local_text.json' and expanded==b
        clean=b.replace(origin,tag);hh=sha(clean)
        assert b==clean.replace(tag,origin)and ledger.count(h.encode())==1
        validate=json.loads(clean)
        assert len([x for x in validate['files'] if x.startswith(tag.decode()+'/')])==3
        ledger=ledger.replace(h.encode(),hh.encode());changes[rel]=clean;oldhashes[h]=hh
        mapping.append([rel,'relative-root',h,hh,expanded.count(origin),''])
    assert len(mapping)==67 and len(changes)==55
    for rel in inventory:
        p=root/rel;b=p.read_bytes()
        if p.suffix=='.gz':b=gzip.decompress(b)
        if rel!='prior_ledger.csv':
            assert not(set(re.findall(r'[a-f0-9]{64}',b.decode('utf-8',errors='ignore')))&set(oldhashes)),rel
    changes['prior_ledger.csv']=ledger
    note=('\n## Paths in the archived records\n\nUnsigned identifier receipts use the token `{ARCHIVE_ROOT}` for the directory containing the earlier survey’s reference tables. The original split and forecast digests bind 12 files containing the initial workstation path. These files remain byte-for-byte unchanged. This package therefore still contains identifying path information. Keep it private. The selected trial replay uses the packaged records and public archive URLs.\n')
    changes['README.md']=(root/'README.md').read_bytes()+note.encode()
    assert not set(changes)&set(protected)
    new={k:sha(changes[k])if k in changes else h for k,h in inventory.items()}
    content=''.join(f'{h}  {n}\n'for n,h in new.items()).encode()
    with (audit/'receipt_paths.csv').open('w',newline='')as f:
        w=csv.writer(f);w.writerow(['file','state','prior_sha256','current_sha256','path_count','sealed_by']);w.writerows(mapping)
    for rel,b in changes.items():(root/rel).write_bytes(b)
    manifest.write_bytes(content)
    assert all(digest(root/k)==v for k,v in new.items())
    assert all(digest(root/k)==inventory[k]for k in protected)
    print('Preserved',len(protected),'distinct sealed inputs, 12 with machine paths. Tagged',len(mapping)-12,'unsigned receipts and updated ledger, README and manifest.')
    print('Manifest',old,'->',digest(manifest))
if __name__=='__main__':run()
