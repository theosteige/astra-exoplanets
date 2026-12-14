"""Lossless local packing of already-released TESSCut responses. No network calls.
Use unpack to recover any selected cache entry before reading it with the original pipeline.
"""
import sys,json,subprocess,hashlib,os,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]/'revisit'
BASE=Path('revisit_work/pixel_cuts')
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rawhash(p):
    with subprocess.Popen(['zstd','-dcq',str(p)],stdout=subprocess.PIPE)as proc:
        h=hashlib.file_digest(proc.stdout,'sha256').hexdigest()
        assert proc.wait()==0
        return h
def inputs():
    resources={}
    for n in ['trial1','trial2','known']:
        sub=ROOT/'release'/n
        reg=json.loads((sub/'visits.json').read_bytes())
        assert reg['lock']==sha(sub/'plan.json')
        for r in reg['visits']:
            if r.get('failure'):continue
            t,s=r['job']['tic'],r['job']['sector']
            f=BASE/str(t)/f'{s}.fits'
            assert not f.is_symlink() and f.resolve().is_relative_to(BASE.resolve())
            assert r==json.loads(f.with_suffix('.json').read_bytes())
            assert f not in resources
            resources[f]=r
    return resources
def main(mode,tic=None,sector=None):
    assert mode in ('pack','unpack','audit','inventory')
    records=inputs()
    print('inventory',len(records),sum(m['bytes']for m in records.values()),flush=True)
    if mode=='inventory':return
    packed=0;tot=0;sz=0
    for f,r in records.items():
        if tic and int(tic)!=int(r['job']['tic']):continue
        if sector and int(sector)!=int(r['job']['sector']):continue
        raw=r['sha256'];z=f.with_suffix('.fits.zst')
        assert (f.is_file()or z.is_file())and not z.is_symlink()
        if f.exists():assert sha(f)==raw and f.stat().st_size==r['bytes']
        if operation:=((mode=='pack'and not z.exists())or(mode=='unpack'and not f.exists())):
            src,dest=(f,z)if mode=='pack'else (z,f)
            tmp=dest.with_suffix(dest.suffix+'.new')
            assert not tmp.exists()
            if mode=='unpack':assert shutil.disk_usage(f.parent).free>12*2**30+r['bytes']
            cmd=['zstd','-q','--single-thread','-3'if mode=='pack'else'-d',str(src),'-o',str(tmp)]
            subprocess.run(cmd,check=True)
            assert (rawhash(tmp)if mode=='pack'else sha(tmp))==raw
            with tmp.open('rb')as fp:os.fsync(fp.fileno())
            tmp.rename(dest)
        if z.exists():
            if mode!='pack'or not operation:assert rawhash(z)==raw
            if mode=='pack'and f.exists():
                assert sha(f)==raw
                f.unlink() # Exact compressed copy round-tripped against signed FITS hash.
            packed+=1
        tot+=r['bytes'];sz+=sum(p.stat().st_size for p in (f,z)if p.exists())
        if packed and packed%20==0:print('verified',packed,'net',tot-sz,flush=True)
    print('total original, retained, difference',tot,sz,tot-sz)
if __name__=='__main__':main(*sys.argv[1:])
