"""Catalog-only GJ 1214 cross-identification before requesting individual light curves."""
from ir_gj_meta import T,R,sha,now
from ir_inventory import read,digest
from pathlib import Path
import re,json,hashlib,csv,zipfile,os
def run():
    d=json.loads((R/str(T)/'metadata.json').read_bytes())
    ids=[str(T),'4393265392167891712','4393265392168829056','17151894+0457496','171519.33+045742.2','Orkaria']
    rx=re.compile('|'.join([r'(?<!\d)'+re.escape(x)+r'(?!\d)'for x in ids]+[r'\b(?:G[Jl]|Gliese)[_ -]*1214(?!\d)',r'\bLHS[_ -]*3275(?!\d)',r'\bUCAC4[_ -]*475-063069']),re.I)
    hits=[];ref=Path(os.environ['HIST'])/'ref';inputs={}
    def examine(n,b):
        inputs[n]=sha(b)
        for j,s in enumerate(b.decode('utf-8','replace').splitlines()):
            x=rx.search(s)
            if x:hits.append(dict(file=n,line=j+1,match=x[0],context=s[max(0,x.start()-25):x.end()+32]))
    for n in ['nasa_ps.dat','nasa_toi.dat','exo_toi.dat','exo_ctoi.dat']:examine(n,(ref/n).read_bytes())
    root=Path('../refs')
    for f in [root/'exo_tree.txt',root/'sky_tree.txt',*sorted(root.glob('tess-*.md')),Path('h_README.md')]:examine(f.name,f.read_bytes())
    meta=json.loads(Path('h_meta.json').read_bytes());assert str(meta['id'])=='24033274'
    for m in meta['files']:
        f=Path('h_'+m['key']);assert 'md5:'+hashlib.md5(f.read_bytes()).hexdigest()==m['checksum']
    with zipfile.ZipFile('h_exoplanets_zenodo.zip')as z:
        for n in z.namelist():
            if n.endswith(('.md','.json','.txt','.csv','.py')):examine('H/'+n,z.read(n))
    v=[x for x in read('reference_periods.csv')if str(x.get('tic'))==str(T)]
    y=dict(utc=now(),tic=T,names=d['names'],raw_exofop_sha=d['sha256'],h_company_doi='10.5281/zenodo.24033274',models=d['planet_parameters'],exofop_upload_names=[r['fname']for r in d['uploaded_files']],alias_hits=hits,source_hashes=inputs,periods=v,scope='Catalogues, posted tag and file metadata, alias search in H Company texts, Exofinder paths, Skydex paths and local TESS reports only. No claim of exhaustive novelty or imaging verification.')
    (R/'cross.json').write_text(json.dumps(y,indent=2)+'\n')
    print(len(inputs),len(hits),sorted({x['file']for x in hits})[:10],len(v))
if __name__=='__main__':run()
