"""Compile compact, replayable discovery outputs and public-archive digests. Reads no new epochs."""
from kb_series import K,star,tess_path,k2_paths,read,digest,roster
from kb_fetch import order,now
from kb_inventory import write
import io,gzip,json,collections
from pathlib import Path
def ledger():
    h,k,t=roster();rows=[]
    for ep,c in k:
        for method in ('sff','pdc'):
            m,p=k2_paths(ep,c,method);v=json.loads(m.read_bytes())
            assert v['extract']==digest(p)
            rows.append(dict(epic=ep,tic=h[ep]['tic'],mission='K2',visit=c,method=method,utc=v['utc'],url=v['url'],sha256=v['sha256'],extracted=v['extract'],n=v['n'],used=1))
    for tic,s in t:
        ep=int(t[tic,s]['epic']);p=tess_path(tic,s)
        if not p.is_file():
            v=json.loads(p.with_suffix('.absent').read_bytes());assert v['code']==404
            rows.append(dict(epic=ep,tic=tic,mission='TESS',visit=s,method='qlp',utc=v['utc'],url=v['url'],sha256='',extracted='',n=0,used=0))
            continue
        v=json.loads(p.with_suffix('.json').read_bytes())
        assert digest(p)==v['extracted_sha']
        rows.append(dict(epic=ep,tic=tic,mission='TESS',visit=s,method=v['method'],utc=v['utc'],url=v['url'],sha256=v['sha256'],extracted=v['extracted_sha'],n=v['quality_zero'],used=1))
    return rows
def public():
    rows=[]
    for f in sorted((K/'records').glob('*/metadata.json')):
        q=json.loads(f.read_bytes());tic=q['tic']
        assert digest(f.with_name('exofop.json'))==q['sha256']
        meta=json.loads(f.with_name('exofop.json.origin').read_bytes())
        pp=sorted({float(x['per']) for x in q['planet_parameters'] if x.get('per')})
        ids=sorted({str(x.get('fid',''))for x in q['uploaded_files']})
        rows.append(dict(tic=tic,name=q['host'],utc=meta['utc'],url=q['exofop'],sha256=q['sha256'],nmodels=len(q['planet_parameters']),periods=' '.join(str(x)for x in pp),files=len(q['uploaded_files']),tags=len(q['tags']),reports=len(q['reports']),file_ids=' '.join(ids)))
    return rows
def compact(e):
    d=json.loads((K/'discovery'/f'{e}.json').read_bytes())
    guided=K/'guided'/f'{e}.json'
    a=json.loads((K/'anchors'/f'{e}.json').read_bytes())
    g=json.loads(guided.read_bytes())if guided.is_file()else dict(epic=e,nanchors=0,attempts=0,screen=[])
    d['peaks']=len(d['peaks'])
    return dict(epic=e,discovery=d,anchors=a,guided=g)
def run():
    assert not (K/'prospective/freeze.json').exists()
    rows=ledger();write('inputs.csv',rows);write('exofop.csv',public())
    status=collections.Counter();buf=io.BytesIO()
    for e in order():
        q=compact(e);buf.write(json.dumps(q,separators=(',',':'),sort_keys=True).encode()+b'\n')
        status['stars']+=1;status['k2_anchors']+=len(q['anchors']['rows'])
        status['k2_anchors_strong']+=sum(x['use']for x in q['anchors']['rows'])
        status['guided_anchors']+=q['guided']['nanchors']
        status['guided_refits']+=q['guided']['attempts']
        d=q['discovery'];status['peaks']+=sum(v for k,v in d['stats'].items()if k.endswith('_peaks'))
        status['refits']+=d['stats'].get('assess',0)
        for name in ('discovery','guided'):
            status[name+'_both_reductions']+=len(q[name]['screen'])
            for r in q[name]['screen']:
                if not r['pass_screen']:continue
                status[name+('_dip'if r['sign']==1 else'_bright')]+=1
                status['pass_with_forecast']+=int(r['ntest']>0)
    data=gzip.compress(buf.getvalue(),compresslevel=7,mtime=0);(K/'series.jsonl.gz').write_bytes(data)
    stats=dict(utc=now(),counts=dict(status),downloads=dict(collections.Counter(r['method'] if r['used'] else 'unavailable' for r in rows)),
               file_digests={f:digest(K/f)for f in ('series.jsonl.gz','exofop.csv','inputs.csv','published.csv','controls.csv','identifier_hits.csv','catalog_check.json','alias.csv','stress.csv','g9_overlap.json','g9_controls.csv','sector91.csv','supplement.csv')})
    print(stats['counts'],stats['downloads'],len(data))
    (K/'summary.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run()
