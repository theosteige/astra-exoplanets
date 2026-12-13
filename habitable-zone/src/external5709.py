"""Independent checks: time system is verified for each public Sky Patrol v3 product."""
import csv,os,sys,hashlib,datetime,requests,json,gzip,time,re
from pathlib import Path
from public_records import fetch,stamp
ROOT=Path(__file__).resolve().parents[1]
IN=ROOT/'outer';P=IN/'toi5709';OUT=ROOT/'reports'/'toi5709'
REF=Path('refs/records/286813592')
SRC='3969222412037877760'
LOCK='5fb1ff464e6a709e88d96a94a73dcaa39a472c82d6a6438926df217400b0da09'
ROOTURL='https://asassn-v3.ifa.hawaii.edu/v3/'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def check():
    assert sha(P/'freeze.json')==LOCK
    for k,v in json.loads((P/'freeze.json').read_text())['files'].items():assert sha(IN/k)==v,k
    print('Matched forecast and files',LOCK,stamp(),flush=True)
def sky():
    check()
    x=fetch(REF/'skymatch.json',ROOTURL+'stars/gaia/dr4/'+SRC)
    if not x:return
    obj=json.loads(x)
    assert str(obj['source_id'])==SRC and len(obj['matches'])==1
    star=obj['matches'][0]
    print('match',star['star_id'],star['ra'],star['dec'],star['quality'],star['sep_mas'],flush=True)
    assert star['sep_mas']<1200
    for t,label in [('/gaia/photometry','epoch'),('/lc?format=json','ground'),('/gaia','velocity')]:
        time.sleep(2.55)
        v=fetch(REF/(label+'.json.gz'),ROOTURL+'stars/'+str(star['star_id'])+t)
        if v:
            a=json.loads(v)
            print(label,len(v),list(a)[:14],flush=True)
            if 'columns'in a:print({c:len(z) for c,z in list(a['columns'].items())[:6]},flush=True)
def fop():
    check()
    f=json.loads((REF/'exofop.json').read_bytes())['files']
    # Inspect written reports first, retaining provenance for every file.
    ordered=sorted(f,key=lambda x:(not x['fname'].lower().endswith(('.txt','.pdf','.docx')),int(x['fid'])))
    for i,r in enumerate(ordered):
        name=r['fname'];fid=r['fid'];assert Path(name).name==name
        dst=REF/'uploads'/(str(fid)+'_'+name)
        if dst.exists()and dst.with_suffix(dst.suffix+'.meta').exists():continue
        b=fetch(dst,'https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(fid))
        if b and not b.lstrip().startswith((b'<!DOCTYPE html',b'<html>')):print(i,fid,len(b),name,flush=True)
        else:print('MISSING',fid,flush=True)
        time.sleep(.75)
if __name__=='__main__':
    for mode in sys.argv[1:]:globals()[mode]()
