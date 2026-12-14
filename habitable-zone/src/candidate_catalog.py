"""Metadata-only exact-identifier triage. Never emit photometric or velocity rows.
Match coordinates, harmonics, uploaded documents and literature separately as
needed for each promoted signal. A matching token alone can be incidental.
"""
import csv,json,hashlib,datetime,sys,zipfile,re,collections
from pathlib import Path
import pandas as pd
import whole_records as w
import select_stars as ss
SCR=Path('refs/records')
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(mode):
    if mode=='deep':
        p=Path('k2/design/deep/clear.csv')
        assert sha(p)=='a08c7a3c41112dd501070f4fa3db290379f76afb9855208f4d4a250848c76b4d'
        x=pd.read_csv(p,dtype={'tm_name':str,'Gaia':str})
        x['tm']=x.tm_name.str.replace('2MASS J','',regex=False)
        x=x.rename(columns={'tid':'tic','Gaia':'sid'})
        d=ROOT/'reports/k2deep'
    elif mode.startswith('far'):
        d=ROOT/'far'/mode
        x=pd.read_csv(d/'stars.csv',dtype={'sid':str,'tm':str,'epic':str,'dr3':str,'kic':str})
    else:raise ValueError(mode)
    d.mkdir(exist_ok=True,parents=True)
    assert x.tic.is_unique and x.tic.notna().all()
    return x,d
def bytecheck(x,d):
    numeric=collections.defaultdict(set);names=collections.defaultdict(set)
    for a in x.itertuples():
        for key in ('tic','sid','epic','dr3','kic'):
            if not hasattr(a,key):continue
            v=str(getattr(a,key))
            if v.isdigit():numeric[v.encode()].add(int(a.tic))
        if isinstance(a.tm,str)and len(a.tm)>12:names[a.tm.encode()].add(int(a.tic))
    ids=set(x.tic)
    stores={}
    hits=[]
    regex=re.compile(rb'[0-9]{8}[+-][0-9]{7}|[0-9]{5,23}')
    def scan(tag,name,b):
        # Numeric tokens can be zero padded. Do not split very long strings.
        seen=set()
        for m in regex.finditer(b):
            token=m[0]
            if (m.start() and b[m.start()-1] in range(48,58))or(m.end()<len(b) and b[m.end()]in range(48,58)):continue
            z=names.get(token) or numeric.get(token.lstrip(b'0'))
            if z:
                for t in z:
                    if t in seen:continue
                    hits.append(dict(tic=t,key=tag,entry=name,alias=token.decode(),offset=m.start()))
                    seen.add(t)
    for tag,field in [('nasa_ps','tic_id'),('nasa_toi','tid'),('exo_toi','TIC ID'),('exo_ctoi','TIC ID'),('k2','tic_id')]:
        p=ss.BASE/'ref'/(tag+'.dat')
        meta=json.loads(p.with_suffix('.json').read_bytes())
        assert sha(p)==meta['sha256']
        n=0
        with p.open(encoding='utf-8-sig')as f:
            reader=csv.DictReader(f)
            assert field in reader.fieldnames
            for n,row in enumerate(reader,1):
                key=row[field].strip().replace('TIC ','')
                match={int(key)}&ids if key.isdigit() else set()
                if tag=='k2':
                    for col in ('epic_hostname','gaia_dr2_id','gaia_dr3_id'):
                        val=row[col].split()
                        if val:match.update(numeric.get(val[-1].encode(),[]))
                for tid in match:
                    hits.append(dict(tic=tid,key=tag,entry=p.name,alias=key,row=n,label=' '.join(row[c] for c in ('pl_name','toi','CTOI','TOI')if c in row)))
        stores[tag]=dict(url=meta['url'],sha256=meta['sha256'],count=n)
    for tag in ('candidate','tce'):
        p=Path('refs/lastovka')/(tag+'_table.txt')
        meta=json.loads(p.with_suffix('.txt.meta').read_bytes())
        assert sha(p)==meta['sha256']
        stores[tag]=dict(url=meta['url'],sha256=meta['sha256'])
        scan(tag,p.name,p.read_bytes())
    print('static',len(hits),flush=True)
    for tag in ['H','exo','sky']:
        if tag in w.INDEX:
            org,rev,digest=w.INDEX[tag]
            url=f'https://codeload.github.com/{org}/zip/{rev}'
            p=Path('refs/publication')/(tag+'-'+rev+'.zip')
            if tag=='exo'and not p.is_file():p=Path('ffi/repository/exo_records.zip')
        else:
            p=Path('outer/h_exoplanets_zenodo.zip')
            url='https://doi.org/10.5281/zenodo.24033274'
            assert sha(p)==w.ZEN
        with zipfile.ZipFile(p)as z:
            rec=w.match(z,p,{},tag!='H')
            if tag!='H':assert rec['tree']==digest
            stores[tag]=dict(url=url,sha256=sha(p),count=rec['file_count'],tree=rec['tree'],bytes=rec['bytes'])
            for a in z.infolist():
                if not a.is_dir():scan(tag,a.filename,a.filename.encode()+b'\n'+z.read(a))
        print(tag,stores[tag]['count'],len(hits),flush=True)
    obj=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),corpora=stores,checks=len(ids),
         aliases=[{k:str(r[k])for k in ('tic','sid','kic','epic','tm','dr3')if k in r}for r in x.to_dict('records')],
         method='TIC column in planet and candidate tables. EPIC and Gaia identifiers also checked for K2. Whole numeric tokens of 5 to 23 digits or compact 2MASS in repository object names and bytes. Offsets include filename and newline. No OCR or nested decompression. No epoch data exported.',
         hits=hits)
    (d/'catalogue.json').write_text(json.dumps(obj,indent=1)+'\n')
def summarize(x,d):
    out=[]
    for a in x.itertuples():
        base=SCR/str(a.tic)
        def contents(name):
            f=base/name
            if not f.exists():return None
            meta=json.loads(f.with_suffix(f.suffix+'.meta').read_bytes())
            assert meta['sha256']==sha(f)
            return meta
        r=dict(tic=int(a.tic),epic=str(getattr(a,'epic','')),archives={n:contents(n)for n in ['exofop.json','toi.csv','ps.csv']})
        if r['archives']['exofop.json']:
            f=json.loads((base/'exofop.json').read_bytes())
            assert isinstance(f,dict)
            r['populated']={k:len(v)for k,v in f.items()if hasattr(v,'__len__')and len(v)}
            r['files']=[{k:v.get(k)for k in ('fname','fext','ftag','ftype','fid','fdesc')}for v in (f.get('files')or[])]
            r['planet_names']=[v['name']for v in (f.get('planet_parameters')or[])if 'name'in v]
            r['names']=f.get('basic_info',{}).get('star_names')
        out.append(r)
    (d/'fop.json').write_text(json.dumps(out,indent=1)+'\n')
    print(len(out),sum(r.get('names')is not None for r in out),collections.Counter(k for r in out for k in r.get('populated',{})))
if __name__=='__main__':
    x,d=load(sys.argv[1])
    {'bytes':bytecheck,'summary':summarize}[sys.argv[2]](x,d)
