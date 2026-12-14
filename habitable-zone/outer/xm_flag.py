"""Record competing orbital and stellar clocks without accessing observation rows."""
from xm_dates import *
import zipfile
def run():
    if TL.exists():raise ValueError('closed')
    d=json.loads((XM/'claims.json').read_bytes())
    a=next(z for z in d['sources']if z['name']=='sky_records.zip')
    f=Path('../ffi/repository')/a['name']
    if dig(f)!=a['sha256']:raise ValueError('repository check')
    with zipfile.ZipFile(f)as archive:b=archive.read('findings/gliese-12-02.md')
    if sha(b)!='e1a6f717eb8c78a0f86a2f4a6dec6ace5975d2c1b7c21ec41b9828d6fb8eedd8':raise ValueError('Skydex')
    text=b.decode();terms=re.findall(r'(?<![0-9.])(?:[1-9]\d?\.?\d*|[1-9]\d{2}\.\d+)\s?(?:d\b|days?\b)',text)
    if '9.647849 d'not in terms or '359 RVs'not in text:raise ValueError('known')
    jwrite(XM/'skydex.json',dict(repository=a,member='findings/gliese-12-02.md',digest=sha(b),days=sorted(set(terms)),rv_count_mentioned=359))
    e=Path('../rv_coord/locks/prongE_espresso_ext_lock.json')
    if dig(e)!=EL:raise ValueError('ESO')
    rec=next(v for v in json.loads(e.read_text())['stars']if v['star_id']=='G 32-5')
    fields='star_id ra_deg dec_deg n_total_nights n_ep1_meta n_ep2_meta'.split()
    p=Path('../rv_neid/protocol');s=p/'protocol_and_split_lock.json';t=p/'frozen_predictions_ep1.json'
    if [dig(s),dig(t)]!=[N1,N2]:raise ValueError('control')
    y=next(v for v in json.loads(s.read_text())['targets']if v['cluster_id']==601)
    q='cluster_id best_name role ra_deg dec_deg nea_hostname ep1_n_exp ep2_n_exp ep1_n_nights ep2_n_nights'.split()
    targets=[g for g in json.loads(t.read_text())['track_a_positive_controls']if g['cluster_id']==601]
    jwrite(XM/'history_special.json',dict(eso=EL,neid=[N1,N2],espresso={k:rec[k]for k in fields},control={k:y[k]for k in q},n_frozen_predictions=len(targets)))
    z=read(XM/'public/models.csv.gz');rows=[]
    for r in read(XM/'priority.csv'):
        name=r['hostname'];g=[x for x in z if x['hostname']==name]
        tic=r['tic'];m=json.loads((XM/'public'/tic/'metadata.json').read_bytes())
        if r['source_id']not in m['names']or r['tm']not in m['names']:raise ValueError('identity '+name)
        p=sorted({num(x['pl_orbper'])for x in g}|{num(v['per'])for v in m['planet_parameters']if v.get('per')})
        r0={num(x['st_rotp'])for x in g if x['st_rotp']}
        if name=='Gliese 12':p.append(9.647849);r0.update([78.5,81.2,83.,90.,108.])
        if name=='GJ 3512':r0.update([87.9,88.,14*365.25])
        rows.append(dict(name=name,tic=tic,n_model=len(g),n_exo=len(m['planet_parameters']),n_files=len(m['uploaded_files']),n_tags=len(m['tags']),n_refs=len(d['hits'][tic]),periods=' '.join(map(str,sorted(p))),activity=' '.join(map(str,sorted(r0)))))
    write(XM/'clocks.csv',rows)
if __name__=='__main__':run()
