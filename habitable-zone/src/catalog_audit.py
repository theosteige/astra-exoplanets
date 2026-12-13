"""Repeat an identifier and alias sweep across the public catalogues available locally.
A negative result is only a prefilter. Full-text, coordinate, period/epoch and
ExoFOP upload review are still necessary on any surviving hypothesis.
"""
from pathlib import Path
import csv,hashlib,json,datetime,io,re,sys,os,zipfile
ROOT=Path(__file__).resolve().parents[1]
PREV=Path(os.environ.get('PREV','previous'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def query(tics):
    terms={}
    def add(t,k):
        if k and len(k)>=7:terms[k.encode()]=int(t)
    with open('survey/stars.csv')as f:
        for r in csv.DictReader(f):
            t=int(r['tic'])
            if t in tics:
                for k in ['tic','source_id','name_2mass']:add(t,r[k])
    for t in tics:
        add(t,str(t))
        j=Path(f'refs/records/{t}/exofop.json')
        if j.is_file():
            basic=json.loads(j.read_bytes()).get('basic_info',{})
            for v in re.findall(r'Gaia DR[234] (\d+)|J(\d{8}[+-]\d{7})',basic.get('star_names','')):
                for vv in v:add(t,vv)
    return terms
def audit(terms,folder):
    from collections import Counter
    hits=[];summary={};high=set(terms.values())
    ptn=re.compile(b'|'.join(re.escape(k)for k in sorted(terms,key=lambda x:-len(x))))
    def scan(corpus,file,data):
        records=summary[corpus]
        records['files']+=1
        seen=set()
        for m in ptn.finditer(data):
            term=m.group(0)
            if term in seen:continue
            i,j=m.span()
            if data[j:j+1].isdigit()or (i>0 and data[i-1:i].isdigit()and data[max(0,i-8):i].strip(b'0')):continue
            seen.add(term)
            # Extract a minimal local context to separate position-only hits.
            excerpt=data[max(0,i-25):j+35].decode(errors='replace')
            hits.append(dict(tic=terms[term],alias=term.decode(),catalogue=corpus,entry=file,context=' '.join(excerpt.split())))
    for name in ['exo','sky','H']:
        base=Path('ffi/repository')
        if name=='H':
            p=Path('outer/h_exoplanets_zenodo.zip')
            meta={'url':'https://doi.org/10.5281/zenodo.24033274','sha256':sha(p)}
        else:
            p=base/(name+'_records.zip')
            meta=json.loads((base/(name+'_records.meta.json')).read_text())
            assert meta['sha256']==sha(p)
        summary[name]={'url':meta['url'],'sha256':meta['sha256'],'files':0}
        if name=='sky':summary[name]['scope']='Extracted and Git-blob-checked Markdown findings only'
        with zipfile.ZipFile(p)as z:
            for q in z.infolist():
                if q.is_dir()or not q.filename.lower().endswith(('.json','.csv','.txt','.md','.ipynb','.html','.yaml','.py','.tex','.tsv','.bib','.rst')):continue
                scan(name,q.filename,q.filename.encode()+b'\n'+z.read(q))
        print(name,summary[name]['files'],len(hits),flush=True)
    for key in ['nasa_ps','nasa_toi','exo_toi','exo_ctoi','k2','lastovka_candidate','lastovka_tce']:
        if key.startswith('lastovka'):
            p=Path('refs/lastovka')/(key.split('_')[-1]+'_table.txt')
            meta=json.loads(p.with_suffix(p.suffix+'.meta').read_text())
        else:
            p=PREV/'ref'/(key+'.dat')
            meta=json.loads(p.with_suffix('.json').read_text())
        assert meta['sha256']==sha(p)
        summary[key]={'url':meta['url'],'sha256':meta['sha256'],'files':0}
        scan(key,p.name,p.read_bytes())
        print(key,len(hits),flush=True)
    report=ROOT/'reports'/folder
    report.mkdir(exist_ok=True,parents=True)
    (report/'catalogue_check.json').write_text(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),ids=sorted(high),terms={k.decode():v for k,v in terms.items()},corpora=summary,hits=hits,limits='Exact TIC, Gaia and compact 2MASS identifier search in named text files. A miss does not exclude aliases, a neighbouring host, a one-event report, a graphic, or material outside this snapshot.'),indent=2)+'\n')
    print('hits',Counter(a['tic']for a in hits),flush=True)
if __name__=='__main__':
    folder=sys.argv[1]
    if len(sys.argv)>2:tics=set(map(int,sys.argv[2:]))
    else:tics=set(z['tic']for z in json.loads((ROOT/'reports'/folder/'triggers.json').read_bytes())['trials'])
    audit(query(tics),folder)
