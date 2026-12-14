"""Read-only file inventory of public TESS discovery caches. This code never removes observations."""
from pathlib import Path
import csv,io,json,hashlib,gzip,re
ROOT=Path(__file__).resolve().parent
GROUPS=[('observations','split.csv'),('deeper/native','deeper/downloads.csv'),('late/native','late/downloads.csv')]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(io.StringIO(p.read_text())))
def records():
    for source,plan in GROUPS:
        f=ROOT/plan;rows=read(f);d={(int(x['tic']),int(x['sector'])):x for x in rows}
        if len(d)!=len(rows):raise ValueError('ambiguous plan')
        for p in sorted((ROOT/source).glob('*/*.npz')):
            j=p.with_suffix('.json')
            if not p.is_file()or not j.is_file()or p.is_symlink()or j.is_symlink():continue
            if not p.resolve().is_relative_to(ROOT/source)or not j.resolve().is_relative_to(ROOT/source):continue
            tic=int(p.parent.name);sec=int(p.stem);r=d.get((tic,sec));rid=f'{tic:016d}'
            if not r or r['role']!='discovery'or r['discovery']!='True'or r['method']!='2min':continue
            z=json.loads(j.read_bytes())
            if z['tic']!=tic or z['sector']!=sec or z['method']!='2min'or z['flux']!='PDCSAP_FLUX':continue
            if not re.fullmatch(r'tess[0-9]+-s%04d-%s-[0-9]+-s_lc\.fits'%(sec,rid),r['file']):continue
            suffix='s%04d/'%sec+'/'.join(rid[i:i+4]for i in (0,4,8,12))+'/'+r['file']
            if z['url']not in {'https://stpubdata.s3.amazonaws.com/tess/public/tid/'+suffix,'https://archive.stsci.edu/missions/tess/tid/'+suffix}:continue
            if not re.fullmatch('[0-9a-f]{64}',z['sha256'])or z['bytes']<=0:continue
            extract=digest(p)
            if extract!=z['extracted_sha']:raise ValueError('mismatch '+str(p))
            yield dict(plan=plan,tic=tic,sector=sec,relative=str(p.relative_to(ROOT)),size=p.stat().st_size,sha256=extract,
                       receipt=digest(j),raw=z['sha256'],raw_size=z['bytes'],archive=z['url'],protected_example=int(tic in (286813592,100608026,332477926,175264879,175261852,178927572,178943458)))
def run():
    rows=list(records());b=io.StringIO(newline='');w=csv.DictWriter(b,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    out=ROOT/'cache_review.csv.gz';payload=gzip.compress(b.getvalue().encode(),mtime=0)
    if not out.exists():out.write_bytes(payload)
    elif out.read_bytes()!=payload:raise ValueError('inventory has changed')
    print(out.name,digest(out),len(rows),sum(z['size']for z in rows))
    for group,plan in GROUPS:
        rows0=[x for x in rows if x['plan']==plan and not x['protected_example']]
        print(group,len(rows0),sum(x['size']for x in rows0))
if __name__=='__main__':run()
