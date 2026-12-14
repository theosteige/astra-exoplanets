"""Lossless bit-pattern differencing for the two previously released TESSCut caches.

Each block is self-contained and reversible. Header and padding bytes are
preserved. Even the bit patterns of NaNs are unchanged on round trip. No
pointing or time series is re-estimated. Reconstruct .fits.zst files with
"restore", then use the original unpack commands.
"""
import io, hashlib, json, struct, sys, subprocess, os, shutil, gc
from pathlib import Path
from astropy.io import fits
import numpy as np
import revisit_pack, mixed_pack
PREFIX=b'CUT2'
def inputs():
    d=revisit_pack.inputs()
    e=mixed_pack.mixed_inputs()
    assert not set(d).intersection(e)
    return {**d,**e}
def Z(b):
    return subprocess.run(['zstd','--single-thread','-5','-cq'],input=b,stdout=subprocess.PIPE,check=True).stdout
def U(b):
    return subprocess.run(['zstd','-cdq'],input=b,stdout=subprocess.PIPE,check=True).stdout
def digest(b):return hashlib.sha256(b).hexdigest()

def encode(b):
    with fits.open(io.BytesIO(b),memmap=False)as h:
        a=h[1];base=a.fileinfo()['datLoc']
        n=a.header['NAXIS2'];stride=a.header['NAXIS1']
        desc=a.columns.dtype
        assert desc.itemsize==stride
        spec=[]
        for name in ['FLUX','FLUX_ERR']:
            col,offset=desc.fields[name]
            assert col.itemsize%4==0
            spec.append((offset,col.itemsize//4))
        assert 0<=spec[0][0] and spec[0][0]+spec[0][1]*4<=spec[1][0]
        assert spec[1][0]+spec[1][1]*4<=stride
    buf=bytearray(b)
    meta=dict(start=base,n=n,width=stride,cuboids=spec,bytes=len(b),sha=digest(b))
    blocks=[]
    for offset,m in spec:
        a=np.ndarray((n,m),dtype='>u4',buffer=buf,offset=base+offset,strides=(stride,4))
        diff=np.empty((m,n),dtype='<u4')
        diff[:,0]=a[0]
        np.subtract(a[1:].T,a[:-1].T,out=diff[:,1:],dtype=np.uint32)
        diff[:]=(diff<<1)^(np.uint32(0)-(diff>>31))
        blocks.append(Z(diff.view('u1').reshape(-1,4).T.tobytes()))
        a.fill(0)
        del diff,a
    blocks.append(Z(buf))
    meta['lengths']=[len(k)for k in blocks]
    js=json.dumps(meta,separators=(',',':')).encode('ascii')
    return PREFIX+struct.pack('>I',len(js))+js+b''.join(blocks)
def decode(b):
    assert b[:4]==PREFIX
    l=struct.unpack('>I',b[4:8])[0]
    m=json.loads(b[8:8+l]);parts=[]
    x=l+8
    for size in m['lengths']:
        parts.append(memoryview(b)[x:x+size])
        x+=size
    assert x==len(b) and len(parts)==3
    buf=bytearray(U(parts[2]))
    assert len(buf)==m['bytes']
    for j,(offset,npix)in enumerate(m['cuboids']):
        a=np.ndarray((m['n'],npix),dtype='>u4',buffer=buf,offset=m['start']+offset,strides=(m['width'],4))
        d=np.frombuffer(U(parts[j]),'u1').reshape(4,-1).T.copy().view('<u4').reshape(npix,m['n'])
        d[:]=(d>>1)^(np.uint32(0)-(d&1))
        np.cumsum(d,axis=1,dtype=np.uint32,out=d)
        a[:]=d.T
        del a,d
    assert digest(buf)==m['sha']
    return buf
def write(p,b):
    with p.open('xb')as f:
        f.write(b);f.flush();os.fsync(f.fileno())

def handle(mode,f,r):
    original=f.with_suffix('.fits.zst')
    packed=f.with_suffix('.fits.shuffle')
    assert all(not x.is_symlink() for x in [f,original,packed])
    assert not f.exists()
    assert original.exists()or packed.exists()
    sha=r['sha256']; size=r['bytes']
    prior=original.stat().st_size if original.is_file() else 0
    if mode=='restore':
        if not original.exists():
            assert shutil.disk_usage('.').free>8*2**30+size
            buf=decode(packed.read_bytes());assert digest(buf)==sha
            tmp=original.with_suffix('.zst.new')
            write(tmp,subprocess.run(['zstd','--single-thread','-3','-cq'],input=buf,stdout=subprocess.PIPE,check=True).stdout)
            assert not original.exists() and revisit_pack.rawhash(tmp)==sha
            tmp.rename(original)
        assert revisit_pack.rawhash(original)==sha
        return prior,original.stat().st_size,sha
    if packed.exists():
        b=decode(packed.read_bytes())
        assert digest(b)==sha and len(b)==size
        if original.exists():assert revisit_pack.rawhash(original)==sha
    else:
        assert mode in ('trial','pack')
        b=U(original.read_bytes())
        assert digest(b)==sha and len(b)==size
        out=encode(b)
        if mode=='trial':
            assert decode(out)==b
            return prior,len(out),sha
        assert shutil.disk_usage('.').free>8*2**30+len(out)
        assert len(out)<prior
        tmp=packed.with_suffix('.shuffle.new')
        write(tmp,out);del out
        assert decode(tmp.read_bytes())==b and not packed.exists()
        tmp.rename(packed)
    if mode=='pack'and original.is_file():
        assert original.stat().st_nlink==1 and revisit_pack.rawhash(original)==sha
        assert digest(decode(packed.read_bytes()))==sha
        original.unlink()
    return prior,packed.stat().st_size,sha

def main(mode,*args):
    assert mode in ('trial','pack','audit','restore')
    files=inputs()
    if args:files={f:r for f,r in files.items()if int(args[0])==int(r['job']['tic'])and(len(args)==1 or int(args[1])==int(r['job']['sector']))}
    if mode=='trial':
        fs=list(files)
        files={f:files[f] for f in (fs[0],fs[-1],max(fs,key=lambda x:files[x]['bytes']))}
    assert files
    a=b=0
    for i,(f,r)in enumerate(files.items(),1):
        raw,new,d=handle(mode,f,r)
        print(i,mode,f,raw,new,d,flush=True)
        a+=raw;b+=new
    print('totals',len(files),a,b)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    main(*sys.argv[1:])

