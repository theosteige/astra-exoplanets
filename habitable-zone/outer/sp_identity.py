"""Join static aliases and aggregate bibliographic and candidate-period checks offline."""
from sp_time import *
def run():
    for name in ('simbad_h','simrefs'):
        if dig(PUBLIC/(name+'.csv.gz'))!=raw(PUBLIC/(name+'.json'))['output']:raise ValueError('identity metadata')
    sim=read(PUBLIC/'simbad_h.csv.gz');refs=read(PUBLIC/'simrefs.csv.gz');fop=raw(PUBLIC/'claims.json');fop['471012369']=raw(PUBLIC/'alias.json')
    nea=read(PUBLIC/'models.csv.gz');hits=raw(PUBLIC/'reports.json')['hits'];tce=read(PUBLIC/'tce_periods.csv')
    result=[]
    for x in roster():
        key=x['target_name']
        if key not in PLAN:continue
        ids={x['source_id']};id3='Gaia DR3 '+x['source_id']
        texts=[id3]+(['2MASS J'+x['tm']]if x['tm']else [])
        entries=[q for q in sim if q['id']in texts]
        assert len(entries)==len(texts)and len(set(z['oid']for z in entries))==1
        q=entries[0];tics=set(x['tic'].split())
        simtics={p.split()[-1]for p in q['ids'].split('|')if p.startswith('TIC ')}
        data=[r for r in refs if r['oid']==q['oid']]
        assert len(data)==int(q['nbref'])
        words='starspot|planet|binar|companion|rotat|activit|radial veloc|sp[il]rou|flare|variab|candidate'
        flagged=[z for z in data if re.search(words,z['title'],re.I)]
        active=[r for r in nea if r['default_flag']=='1'and (r['tic_id'].split(' ')[-1]in tics or r['gaia_dr3_id']==id3)]
        result.append(dict(star=key,simbad=q['main_id'],type=q['otype'],sp=q['sp_type'],refs=len(data),focus=len(flagged),latest=max(x['bibcode'][:4]for x in data),
                tics=x['tic'],extra=' '.join(sorted(simtics-tics)),nea=len(active),toi=sum(int(fop[t]['tois'])for t in tics),ctoi=sum(int(fop[t]['ctois'])for t in tics),
                tces=' '.join(sorted(set(z['period']for z in tce if z['tic']in tics))),public_hits=len([z for z in hits if str(z['tic'])in tics])))
    write(SP/'identities.csv',result)
    print([(q['star'],q['simbad'],q['refs'],q['extra'],q['nea'])for q in result])
if __name__=='__main__':run()
