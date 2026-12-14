"""Pre-test alias screening for the distant-star and Kepler offset experiments.

Record access failures as gaps. Use raw catalogue receipts for stellar IDs
even when the star has no prior TOI. A match in a binary or decimal string
is not a claim of an exoplanet.
"""
from pathlib import Path
import sys,json,gzip,re,zipfile,hashlib
import pandas as pd
from public_records import R
from far_scenes import TOP, HERE, choices, read, save, roster, fd
REP=TOP/'reports'
SEX=TOP/'provenance/scix'
ARC=TOP/'provenance/abstracts'
CROSS={122295332:'LSPM J1920+4039',121947405:'LSPM J1917+4007',236743275:'LSPM J1658+2544'}
KICS=(9991488,5442725,5002836,7298281,10426116,11013072)
def web(tic):
    root=R/str(tic)
    parents={}
    def fetch(key):
        f=root/key;m=read(f.with_suffix(f.suffix+'.meta'));b=f.read_bytes()
        if key.endswith('.gz'):b=gzip.decompress(b)
        assert m['status']==200 and m['bytes']==len(b)and m['sha256']==hashlib.sha256(b).hexdigest()
        parents[key]=m
        return b
    confirmed=tic==236743275
    for key in ['ps.csv','toi.csv']:
        a=fetch(key).decode().strip().splitlines()
        assert a[0].startswith(('pl_name,','tid,'))
        if confirmed and key=='ps.csv':
            assert len(a)>1 and all(q.strip('"').startswith('GJ 649 b') for q in a[1:])
        else:assert len(a)==1
    raw=json.loads(fetch('exofop.json'))
    page=fetch('exofop.html.gz').decode()
    info=raw['basic_info'];assert int(info['tic_id'])==tic
    if not confirmed:
        assert not info['confirmed_planets']and all(not raw.get(x)for x in ('tois','ctois','planet_parameters','time_series'))
    r={int(k or 1):json.loads(v)for k,v in re.findall(r'var rowData(\d*) *= *(\[.*\]);',page)}
    assert len(r)==10,(tic,list(r))
    if not confirmed:assert not any(r[k] for k in (1,2,3,9)),tic
    note=re.search(r'Observing Notes\s*<span class="super">\s*(\d+)',page)
    assert note and int(note[1])==0,tic
    assert sorted(x['fname']for x in raw['files'])==sorted(x['fname']for x in r[10])
    tags=sorted({str(v) for vals in r.values() for row in vals for k,v in row.items() if v and k.lower().endswith('tag')})
    desc=sorted({str(v)for vals in r.values()for row in vals for k,v in row.items()if v and k.lower().endswith(('notes','desc','comment'))})
    hits=[x for x in desc if re.search(r'planet|eclips|transit|timing|ctoi|candidate',x,re.I)]
    files=[]
    for x in raw['files']:
        assert tic in CROSS and 'Robo-AO' in x['fdesc']and x['ftype']=='Image'
        name=x['fname']
        assert name==Path(name).name
        a=fetch('uploads/'+str(x['fid'])+'_'+name)
        if name.endswith('.pdf'):
            assert a.startswith(b'%PDF-')
            kind='Inspected observation summary, '+CROSS[tic]+'. No companions detected according to image header.'
        else:
            assert name.endswith('.txt') and b'lock position' in a
            kind='Two-column contrast curve, limited to reported range.'
        files.append({**{k:x[k]for k in ('fname','ftag','ftype','fid','fdesc')},'check':kind})
    assert len(files)==(2 if tic in CROSS else 0)
    return dict(tic=tic,names=info['star_names'],n_notes=int(note[1]),tags=tags,text_hits=hits,uploads=files,
        grids={str(k):len(v)for k,v in r.items()},inputs=parents)
def verify_cat(label,ids,confirmed=False):
    directory=REP/label
    c=directory/'catalogue_check.json';a=directory/'public_repositories.json'
    d=read(c);g=read(a);assert set(ids).issubset(g['terms'])
    assert set(g['catalogs'])=={'H','sky','exo'}
    if confirmed:assert d['hits']and all(x['catalogue']=='nasa_ps' for x in d['hits'])
    else:assert not d['hits']
    collisions=[]
    for key,x in g['catalogs'].items():
        z=x['hits'].get('id',[])
        if not z:continue
        assert key=='sky'
        ref=Path('refs/publication')/('sky-'+x['url'].split('/')[-1]+'.zip')
        assert fd.sha(ref)==x['sha256']
        with zipfile.ZipFile(ref)as h:
            for fname,term,pos in z:
                f,=[p for p in h.namelist()if p.endswith('/'+fname)]
                b=h.read(f)
                # Also scan all other occurrences of the same identifier in
                # the affected file, avoiding false matches on longer IDs.
                pat=rb'(?<![0-9.])'+re.escape(term.encode())+rb'(?![0-9.])'
                assert not re.search(pat,b) and not re.search(pat,fname.encode()),(fname,term,pos)
                collisions.append(dict(source=key,file=fname,term=term,reason='Substring in unrelated numeric field'))
    return collisions,[a,c]
def narrow(tic,ids,f,scix):
    w=web(tic);catalog,files=verify_cat(f,ids)
    a=SEX/(scix+'.json')
    s=read(a)
    assert all(x in s['query']for x in ids) and s['count']==0
    paths=[*files,a]
    w.update(unrelated=catalog,sources={str(k.relative_to(TOP)):fd.sha(k)for k in paths},
         limitations=['No complete OCR or unpublished records.','Direct arXiv API incomplete due to timeout and HTTP 429. SciX includes indexed preprints.'])
    print(tic,len(w['uploads']),len(catalog),w['text_hits'],flush=True)
    return w
def run():
    a=choices();r=roster()
    out=[]
    for v in r[r.tic.isin(a[a.sign==1].tic)].itertuples():
        out.append(narrow(v.tic,[str(v.tic),str(v.tm),str(v.source_id)],'far1_positive','far_'+str(v.tic)+'_pre'))
    assert len(out)==10
    save(HERE/'priority.json',out)
def kic():
    out=[]
    for k in KICS:
        label='kic'+str(k)+'_timing'
        ids=read(REP/label/'public_repositories.json')['terms']
        assert ids[0]==str(k) and len(ids)==4
        out.append(narrow(int(ids[1]),ids,label,'kic'+str(k)+'_pre'))
    save(REP/'kepler_fallback6'/'priority.json',out)
def gj():
    w=web(236743275)
    _,q=verify_cat('gj649_early',['GJ 649','236743275','HIP 83043'],True)
    q+=[SEX/'gj649_vel_pre.json',ARC/'g649_abstract1.json']
    w.update(sources={str(k.relative_to(TOP)):fd.sha(k)for k in q},notes=[
       'Exclude GJ 649 b. Three published orbital solutions in the query.',
       'Historical 4.476 d alternative in Wittenmyer et al. 2013, https://www.exoplanet.eu/catalog/gj_649_c--1305/ . Treat as pre-existing irrespective of later acceptance.',
       '70 matches to broad SciX query. Additional period-specific screening required on any promotion. Direct arXiv returned HTTP 429.'])
    save(REP/'gj649_early'/'priority.json',w)
if __name__=='__main__':
    assert __debug__
    {'gj':gj,'kic':kic,'far':run}[sys.argv[1]]()

