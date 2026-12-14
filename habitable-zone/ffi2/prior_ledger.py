"""Collate all discovery-stage archive checks, preserving missing values explicitly."""
from pathlib import Path
from collections import Counter
import gzip,json,hashlib,re,pandas as pd

def load(p,default=None):
    if not p.is_file():return default
    data=p.read_bytes()
    return json.loads(gzip.decompress(data)if p.suffix=='.gz'else data)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def tags(x):
    if isinstance(x,dict):
        for k,v in x.items():
            if 'tag'in k.lower()and v:yield k
            yield from tags(v)
    if isinstance(x,list):
        for item in x:yield from tags(item)
def audit():
    records=[];files=[]
    for p in sorted(Path('priority').glob('*/scan.json')):
        b=p.parent;s=load(p);t=s['tic'];g=s['g'];assert int(b.name)==t
        x=load(b/'exofop.json');assert int(x['basic_info']['tic_id'])==t
        community=[]
        for name in ['exofop.html.gz','retry.html.gz']:
            if not (b/name).is_file():continue
            raw=gzip.decompress((b/name).read_bytes()).decode(errors='replace')
            if 'CTOI'in raw and str(t)in raw and len(raw)>20000:
                community=re.findall(r'Community Planet Candidates\s*<span[^>]*>([0-9]+)',raw)
                break
        counts={k:len(x.get(k)or [])for k in ['planet_parameters','tois','ctois','time_series','files','imaging','spectroscopy','stellar_companions']}
        extended=load(b/'annex.json',{})
        tr=load(b/'gaia_focus.json',{});sc=load(b/'scix.json',{});lc=load(b/'local_text.json')
        rows=load(b/'arxiv_site.json',[]);api=s.get('arxiv',{})
        if 'n' not in api and (b/'arxiv_advanced.html.gz').is_file():
            from advanced_proof import proof
            api=proof(b,s['aliases'])
        records.append(dict(survey_id=s['survey_id'],source_id=g,tic=t,attempted=Path(f'forecasts/{g}.json').exists(),aliases=' | '.join(s['aliases']),
            ps=len(s['ps']),toi=len(s['toi']),exofop_json=digest(b/'exofop.json'),tag_keys=' '.join(tags(x)),community=' '.join(community),**counts,
            local_hits=len(lc['hits']),local_receipt=digest(b/'local_text.json'),n_local_inputs=len(lc['files']),
            datacite_zenodo_doi_count=s.get('datacite',{}).get('n'),zenodo_count=s.get('zenodo',{}).get('n'),
            zenodo_hits=' | '.join(str(v['id'])+' '+v['metadata']['title'] for v in load(b/'zenodo.gz',{}).get('hits',{}).get('hits',[])),
            expanded_datacite_count=extended.get('datacite_all',{}).get('n'),expanded_zenodo_count=extended.get('zenodo_more',{}).get('n'),
            scix_count=sc.get('count'),arxiv_count=api.get('n'),arxiv_source=api.get('method','API'if 'n'in api else 'Unavailable'),
            arxiv_direct_count=sum(1 for v in rows if v['known_empty']),dr4_eclipse_complete=tr.get('vari_eclipsing_binary',{}).get('complete'),
            dr4_eclipse_hits=len(tr['vari_eclipsing_binary']['rows']) if tr else None))
        for m in sorted(b.glob('*.meta')):
            v=load(m);u=m.with_suffix('')
            if not u.is_file()or not all(k in v for k in ['url','sha256','status']):continue
            buf=u.read_bytes()
            assert hashlib.sha256(gzip.decompress(buf)if u.suffix=='.gz'else buf).hexdigest()==v['sha256'],m
            files.append(dict(tic=t,file=str(u),sha256=v['sha256'],url=v['url'],request=v.get('requested'),received=v.get('received'),status=v['status']))
    a=pd.DataFrame(records).sort_values('survey_id');a.to_csv('prior_ledger.csv',index=False)
    pd.DataFrame(files).to_csv('prior_inputs.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    q=a[a.attempted];assert (q.community=='0').all() and (q.tag_keys=='').all()
    assert not q[['tois','ctois','planet_parameters','toi','ps','time_series','files','local_hits','expanded_datacite_count','expanded_zenodo_count','arxiv_count','dr4_eclipse_hits']].isna().any().any()
    assert q[['tois','ctois','planet_parameters','toi','ps','time_series','files','local_hits','expanded_datacite_count','expanded_zenodo_count','arxiv_count','dr4_eclipse_hits']].to_numpy().sum()==0
    assert q.scix_count.notna().all() and q.scix_count.sum()==1 and q[q.scix_count>0].tic.tolist()==[71274837]
    print('PRIOR',len(a),'targets, checked metadata payloads',len(files),'forecast targets',len(q))
    print('Raw tag keys',Counter(a.tag_keys),'community',Counter(a.community),'ExoFOP file entries',int(a.files.sum()))
    print('Query coverage',a[['arxiv_count','scix_count','expanded_datacite_count','expanded_zenodo_count','dr4_eclipse_complete']].notna().sum().to_dict())
if __name__=='__main__':audit()
