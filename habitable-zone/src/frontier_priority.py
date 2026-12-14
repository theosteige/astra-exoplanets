"""Verify pre-test public identifications against cached raw records."""
import gzip,json,re,hashlib,zipfile
import pandas as pd
from pathlib import Path
from frontier_scenes import C,HERE,TOP,write,hashf
from public_records import R
def audit(tic,sid,ads):
    def check(k):
        p=R/str(tic)/k
        v=p.read_bytes()
        if k.endswith('.gz'):v=gzip.decompress(v)
        m=json.loads(p.with_suffix(p.suffix+'.meta').read_bytes())
        assert m['status']==200 and len(v)==m['bytes']and m['sha256']==hashlib.sha256(v).hexdigest()
        res[k]=m
        return v.decode()
    res={}
    for name in ('ps.csv','toi.csv'):
        q=check(name).strip().splitlines()
        assert q[0].startswith(('pl_name,','tid,')) and len(q)==1
    a=json.loads(check('exofop.json'))
    assert str(a['basic_info']['tic_id'])==str(tic)and not a['basic_info']['confirmed_planets']
    assert all(not a.get(k)for k in ['tois','ctois','planet_parameters','time_series'])
    page=check('exofop.html.gz')
    if tic==131798951:
        assert 'var rowData'not in page
        page=check('exofop2.html.gz') # retry after a truncated HTTP 200
    r={int(k or 1):json.loads(v)for k,v in re.findall(r'var rowData(\d*) *= *(\[.*\]);',page)}
    assert len(r)==10 and not any(r[k] for k in (1,2,3,9))
    notes=re.search(r'Observing Notes\s*<span class="super">\s*(\d+)',page)
    assert notes and int(notes[1])==0
    assert sorted(x['fname']for x in a['files'])==sorted(x['fname']for x in r[10])
    tags=sorted({str(v) for vals in r.values() for row in vals for k,v in row.items() if v and k.lower().endswith('tag')})
    descr=sorted({str(v)for vals in r.values()for row in vals for k,v in row.items()if v and k.lower().endswith(('notes','desc','comment'))})
    hits=[x for x in descr if re.search(r'planet|eclips|transit|timing|ctoi|candidate',x,re.I)]
    label='fr'+str(tic)
    pref=TOP/'reports'/label
    papers=TOP/'provenance'/'abstracts'/(label+'.json')
    ar=json.loads(papers.read_bytes())
    assert ar['count']==0 and ar['status']==200
    ids=[]
    for f in ('catalogue_check.json','public_repositories.json'):
        x=json.loads((pref/f).read_bytes())
        if 'corpora' in x:
            assert not x['hits']
        else:
            t=x['terms']
            assert str(sid)in t and str(tic)in t
            assert all(k in ar['query']for k in t)
            assert set(x['catalogs'])=={'exo','sky','H'}
            for name,item in x['catalogs'].items():
                q=item['hits'].get('id',[])
                if not q:continue
                assert tic==272559199 and name=='sky'
                z=Path('refs/publication')/('sky-'+item['url'].split('/')[-1]+'.zip')
                assert hashf(z)==item['sha256']
                with zipfile.ZipFile(z)as h:
                    for row in q:
                        suffix=row[0]
                        fname,=[k for k in h.namelist()if k.endswith('/'+suffix)]
                        buf=h.read(fname)
                        assert not re.search(rb'(?<![0-9.])272559199(?![0-9.])',buf)
                        ids.append(dict(file=suffix,reason='Numeric substring only in unrelated target'))
        res[f]=dict(path=str((pref/f).relative_to(TOP)),sha256=hashf(pref/f))
    res['arxiv']=dict(path=str(papers.relative_to(TOP)),sha256=hashf(papers))
    matches=[f for f,j in ads.items() if all(k in j['query'] for k in t) and j['count']==0]
    assert matches,(tic,t)
    res['scix']=[dict(path=str(f.relative_to(TOP)),sha256=hashf(f))for f in matches]
    return dict(tic=tic,source=str(sid),names=a['basic_info']['star_names'],notes=int(notes[1]),
        tags=tags,files=[{k:x[k]for k in ('fname','ftag','ftype','fid','fdesc')} for x in a['files']],
        text_review=hits,grid_rows={str(k):len(v)for k,v in r.items()},id_hits=ids,receipts=res)
def run():
    a=pd.read_csv(C/'forecast.csv.gz').query('sign==1').drop_duplicates('tic')
    ads={f:json.loads(f.read_bytes())for f in (TOP/'provenance/scix').glob('fr*.json')}
    out=[]
    for row in a.itertuples():
        item=audit(row.tic,row.source_id,ads)
        if item['text_review']or item['files']or item['id_hits']:print(row.tic,item['text_review'],len(item['files']),item['tags'],item['id_hits'])
        out.append(item)
    assert len(out)==25
    write(HERE/'priority.json',out)
if __name__=='__main__':run()
