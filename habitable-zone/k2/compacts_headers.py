"""Immutable discovery-stamp geometry only, preserving all other campaigns and measurements."""
from pathlib import Path
import re,csv,gzip,json,time,zlib,io,shutil,sys
from acquire import LOCK,D,sha,session,stamp,sample,paths
ROOT=D/'compacts'/'footprints'
GUARD=ROOT/'members.csv'
PLAN=ROOT/'plan.json'
CG='cb9761b3827e2e5ea5549321d3658c0ce954df2eef834392ccdda0b1e1c32ca1'
SIZE=24576
ALLOWED={'SIMPLE','XTENSION','NAXIS','KEPLERID','CAMPAIGN','CHANNEL','MODULE','OUTPUT','EXTNAME'}
def keep(p,data):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists():assert p.read_bytes()==data,p
    else:
        with p.open('xb')as f:f.write(data)
def blob(d):return (json.dumps(d,indent=2,sort_keys=True)+'\n').encode('utf8')
def rows(p):return list(csv.DictReader(p.open()))
def endpoint(e,c):
    if c not in [5,6]or sample()[e].train!=(c,):raise ValueError('Not a pre-existing single D campaign')
    x=str(e)
    tail=f'target_pixel_files/c{c}/{x[:4]}00000/{x[4:6]}000/ktwo{e}-c{c:02d}_lpd-targ.fits.gz'
    return ['https://archive.stsci.edu/missions/k2/'+tail,'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/'+tail]
def roster(freeze):
    # Only the earlier D receipts are consulted. No survey or return data values.
    if freeze:keep(GUARD,Path('tmp/compacts/guarded.csv').read_bytes())
    assert sha(GUARD.read_bytes())==CG
    x=[r for r in rows(GUARD)if r['group_clear']=='True']
    assert len(x)==81 and len({v['epic']for v in x})==81 and len({v['center']for v in x})==30
    assert sum(r['train']=='5'for r in x)==21 and sum(r['train']=='6'for r in x)==60
    signed={(int(r['epic']),int(r['code'])):r for r in rows(D/'inputs.csv')}
    if freeze:
        saved={}
        for r in x:
            e=int(r['epic']);c=int(r['train']);p,s=paths(e,c)
            saved[r['epic']]=json.loads(s.read_bytes())
        keep(ROOT/'spent.json',blob(saved))
    past=json.loads((ROOT/'spent.json').read_bytes())
    assert set(past)=={r['epic']for r in x}
    out=[]
    for r in x:
        e=int(r['epic']);c=int(r['train']);p=sample()[e];q=past[r['epic']]
        assert c in (5,6)and p.train==(c,)and p.test==(int(r['test']),)and c not in p.test
        assert q['epic']==e and q['camp']==c and q['mode']=='train'and q['lock']==LOCK
        assert q['sha256']==signed[e,c]['sha256']and int(signed[e,c]['rows_withheld'])==0
        out.append(dict(epic=e,campaign=c,center=int(r['center']),sha256_D=q['sha256'],original_utc=q['time'],urls=endpoint(e,c)))
    return out

def decode(raw,epic,campaign):
    # FITS records are exactly 2880 bytes. Request one record per inflation
    # step. Never ask the inflater for even one byte after the second END.
    if not (len(raw)<=SIZE and raw.startswith(b'\x1f\x8b')):raise ValueError('Wrong byte envelope')
    stream=zlib.decompressobj(16+zlib.MAX_WBITS)
    tail=raw;counts=[];digests=[];headers=[]
    for ext in range(2):
        found=False;fields={};rawhdr=b''
        for i in range(24):
            record=stream.decompress(tail,2880)
            tail=stream.unconsumed_tail
            if len(record)!=2880:raise ValueError('Truncated prefix')
            rawhdr+=record
            if not i:
                assert record[:8]==(b'XTENSION'if ext else b'SIMPLE  ')
            for start in range(0,2880,80):
                card=record[start:start+80]
                if card==b'END'+b' '*77:
                    assert record[start+80:].strip(b' ')==b''
                    found=True;break
                key=card[:8].strip().decode('ascii')
                if key in ALLOWED or re.fullmatch(r'T(TYPE|DIM)\d+|[12](CRV|CRP|CDL|CTY)\d+P',key):
                    fields[key]=card[10:].split(b'/')[0].strip().strip(b"'").strip().decode('ascii')
            if found:break
        if not found:raise ValueError('Missing FITS header END')
        counts.append(len(rawhdr));digests.append(sha(rawhdr));headers.append(fields)
        if ext==0:
            assert fields['SIMPLE']=='T' and fields['NAXIS']=='0'
            assert int(fields['KEPLERID'])==epic and int(fields['CAMPAIGN'])==campaign
        else:assert fields['XTENSION']=='BINTABLE'and fields['NAXIS']=='2'
    a,h=headers
    # Only scalar geometry metadata can leave this function.
    k,=[key[5:]for key,v in h.items()if key.startswith('TTYPE')and v=='FLUX']
    dims=list(map(int,re.findall(r'\d+',h['TDIM'+k])))
    assert len(dims)==2 and all(0<n<512 for n in dims)
    c=int(a['CHANNEL']);m=int(a['MODULE']);o=int(a['OUTPUT'])
    assert 1<=c<=84 and 1<=m<=25 and 1<=o<=4
    axes=[]
    for axis,n in enumerate(dims,1):
        def read(s):return h[str(axis)+s+k+'P']
        crv,crp,d=map(float,[read('CRV'),read('CRP'),read('CDL')])
        assert d==1. and read('CTY').upper() in ('RAWX','RAWY','COLUMN','ROW')
        z=crv+(1.-crp)*d
        assert abs(z-round(z))<1.e-5 and -50<=z<1200
        axes.append([round(z),round(z)+n-1])
    return dict(bounds=axes,shape=dims,channel=c,module=m,output=o,header_bytes=counts,
      decoded_bytes=sum(counts),header_sha256=digests,received_compressed=len(raw),
      consumed_compressed=len(raw)-len(tail),compressed_sha256=sha(raw),table_bytes_returned=0)

def synthetic():
    def hdr(d):
        b=b''.join((str(k).ljust(8)+'= '+str(v)).ljust(80).encode()for k,v in d.items())+b'END'+b' '*77
        return b.ljust(2880*((len(b)+2879)//2880),b' ')
    primary=hdr(dict(SIMPLE='T',NAXIS=0,CHANNEL=37,MODULE=13,OUTPUT=1,KEPLERID=211111111,CAMPAIGN=5))
    bintable=hdr(dict(XTENSION="'BINTABLE'",NAXIS=2,TTYPE5="'FLUX'",TDIM5="'(9,12)'",**{
        '1CTY5P':"'RAWX'",'1CRP5P':'1.','1CRV5P':'93.','1CDL5P':'1.','2CTY5P':"'RAWY'",'2CRP5P':'1.','2CRV5P':'327.','2CDL5P':'1.'}))
    refs=[]
    for byte in (b'Q',b'0',b'\0'):
        r=decode(gzip.compress(primary+bintable+byte*100000,mtime=0),211111111,5)
        assert r['bounds']==[[93,101],[327,338]]and r['decoded_bytes']==len(primary)+len(bintable)
        refs.append(r['header_sha256'])
    assert refs[0]==refs[1]==refs[2]
    for body in [primary.replace(b'NAXIS   = 0',b'NAXIS   = 1')+bintable,primary[:111]]:
        try:decode(gzip.compress(body,mtime=0),211111111,5)
        except (ValueError,AssertionError):pass
        else:raise AssertionError('Bad input was not rejected')
    return dict(input_shapes=3,identical_headers=True,bad_envelopes_rejected=2,body_returned=0)

def check(digest=None,freeze=False):
    if not __debug__:raise RuntimeError('Assertions required')
    x=roster(freeze)
    inputs=['compacts_headers.py','acquire.py','design/inputs.csv','design/split.json','design/sample.csv',str(GUARD),str(ROOT/'spent.json')]
    s=dict(bounds=SIZE,rule='Only the exact 81 discovery C5/C6 target-pixel headers. Never request a return product. Stop after second header, no table values or image data. Preserve failures.',inputs={k:sha(Path(k).read_bytes())for k in inputs},synthetic=synthetic(),targets=x)
    if freeze:keep(PLAN,blob(dict(utc=stamp(),**s)))
    plan=json.loads(PLAN.read_bytes());del plan['utc']
    assert plan==s
    h=sha(PLAN.read_bytes())
    if not freeze:assert digest==h
    print(h,len(x),flush=True)
    return x

def run(digest,pilot):
    x=check(digest)
    for a in x[:1]if pilot else x:
        e=a['epic'];c=a['campaign']
        p=ROOT/'bounded'/f'{e}_{c}.json'
        if p.exists():continue
        for i,url in enumerate(a['urls']):
            proof=ROOT/'failures'/f'{e}_{c}_{i}.json'
            if proof.exists():continue
            assert shutil.disk_usage('.').free>=int(12.25*2**30)+1000000
            time.sleep(1.85)
            start=stamp();meta=dict(epic=e,campaign=c,url=url,start=start,plan=digest)
            try:
                with session().get(url,headers={'Range':f'bytes=0-{SIZE-1}','Accept-Encoding':'identity'},stream=True,timeout=(8,40),allow_redirects=False)as response:
                    meta['status']=response.status_code
                    assert response.status_code in (200,206)
                    assert response.headers.get('Content-Encoding','identity').lower()=='identity'
                    if response.status_code==206:assert response.headers['Content-Range'].startswith('bytes 0-')
                    raw=response.raw.read(SIZE,decode_content=False)
                assert len(raw)==SIZE
                meta['compressed_sha256']=sha(raw)
                meta.update(decode(raw,e,c))
            except Exception as exc:
                meta.update(error=type(exc).__name__,detail=str(exc)[:90],line=exc.__traceback__.tb_lineno)
                keep(proof,blob(meta));print('header unavailable',e,i,type(exc).__name__,str(exc)[:70],flush=True)
                continue
            meta['end']=stamp();keep(p,blob(meta));print(e,c,meta['bounds'],meta['header_bytes'],flush=True)
            break
        if not p.exists():raise RuntimeError('Stop on metadata failure')
if __name__=='__main__':
    if sys.argv[1]=='--freeze':check(freeze=True)
    elif sys.argv[1]=='--headers':run(sys.argv[2],'--pilot'in sys.argv)
    else:check(sys.argv[1])
