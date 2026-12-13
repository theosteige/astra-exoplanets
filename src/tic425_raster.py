"""Read the science plots, including the nested ExoFOP PNGs, offline on macOS.

Build with clang -fobjc-arc -framework Foundation -framework Vision
src/tic425_raster.m -o logs/t425_raster. Raw recognition stays in logs, only
the counts, numeric match sets and image hashes are exported. Text recognition
can miss labels and cannot establish priority on its own.
"""
from pathlib import Path
import subprocess,json,hashlib,zipfile,re,struct,csv,shutil,io,sys
local=Path('logs/ocr425')
base=Path('data/focused/425561347/fop')
R=Path('results/tic425561347/priority')
def imgs():
    with (R/'files.csv').open()as inp:rows=list(csv.DictReader(inp))
    for r in rows:
        f=base/r['file']
        assert f.parent==base
        if f.suffix=='.png':
            b=f.read_bytes()
            assert hashlib.sha256(b).hexdigest()==r['sha256']
            yield r['fid'],f.name,b
    for tag,f in [('H24033274',Path('ref/prior_scan/h24033274_exoplanets_zenodo.zip'))]+[(r['fid'],base/r['file'])for r in rows if r['file'].endswith('.zip')]:
        with zipfile.ZipFile(f)as z:
            for n in z.infolist():
                if n.filename.lower().endswith('.png'):
                    assert n.file_size<50_000_000
                    yield tag,n.filename,z.read(n)
def read(p,blob,sha):
    f=local/(sha+'.json')
    if not f.exists():
        assert blob[:8]==b'\x89PNG\r\n\x1a\n'
        p.stdin.write(struct.pack('<I',len(blob))+blob);p.stdin.flush()
        line=p.stdout.readline()
        if not line:raise RuntimeError('vision error')
        assert type(json.loads(line))==list
        f.write_bytes(line)
    return json.loads(f.read_bytes())
def main():
    local.mkdir(exist_ok=True)
    result=[]
    p=subprocess.Popen(['logs/t425_raster'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    try:
        for fid,path,blob in imgs():
            ident=hashlib.sha256(blob).hexdigest()
            hits=read(p,blob,ident)
            text=' '.join(s for s,c in hits)
            def find(expr):return '|'.join(sorted(set(re.findall(expr,text))))
            trial=find(r'(?<![0-9])14[\.,]\s*2(?:[345][0-9]{0,7}|(?!\d))')
            known=find(r'(?<![0-9])(?:5[\.,]\s*7(?:7[0-9]{0,8}|8\b)|2[\.,]\s*2(?:1[56][0-9]{0,8}|2\b))')
            timing=find(r'2044[.,]1[2345][0-9]{0,7}')
            result.append(dict(fid=fid,member=path,sha256=ident,words=len(hits),numeric_near=trial,prior=known,epoch=timing))
            if len(result)%10==1 or trial or timing:print(len(result),fid,len(hits),trial,known,timing,flush=True)
            if 'sample'in sys.argv and len(result)==4:return
    finally:
        p.stdin.close()
        if p.wait()!=0:raise RuntimeError('OCR failed')
    assert len(result)==264
    dest=R/'plot_scan.csv'
    with dest.open('w')as s:
        w=csv.DictWriter(s,fieldnames=list(result[0]),lineterminator='\n')
        w.writeheader();w.writerows(result)
    shutil.copyfile(dest,Path('release/TOI-2215/checks/priority/plot_scan.csv'))
    for name in ['words','numeric_near','prior','epoch']:print(name,sum(bool(x[name])for x in result))
if __name__=='__main__':main()
