"""Metadata warnings, sensitivity windows and exact withheld anti-join."""
from ct_meta import *
def build():
    if (T/'allocation.json').exists():raise FileExistsError
    a=json.loads((T/'metadata.json').read_bytes());b=json.loads((T/'binary.json').read_bytes());d=json.loads((T/'gaia_extra.json').read_bytes());pub=json.loads((T/'reports.json').read_bytes())['hits']
    rows=read(T/'stars.csv');summary=[]
    for r in rows:
        t=r['tic'];v=a[t];tags=[]
        rec=dict(tic=t,source=r['source'],name=r['name'],separation=r['sep_arcsec'],eclipsing_catalog=int(b[t].get('match',False)),flags=' '.join(k for k,u in v['flags'].items()if u),indexed_refs=len([z for z in pub if z['tic']==t]),claimed_periods=' '.join(z['per']for z in v['planet_parameters']))
        if rec['eclipsing_catalog']:tags.append('Villanova')
        if v['flags'].get('eclips')or v['flags'].get('binary'):tags.append('ExoFOP')
        for k in [3,4]:
            alias='gaiadr'+str(k);key=alias+'.gaia_source';s=d[key]if k==4 else b[key];sid=s['ids'][t];q=next(x for x in s['rows']if x['source_id']==sid)
            rec[f'dr{k}']=sid;rec[f'ruwe{k}']=q['ruwe'];rec[f'ipd{k}']=q['ipd_frac_multi_peak']
            if k==4:
                v1,v2=positions([(r['ra'],r['dec']),(q['ra'],q['dec'])]);sep=np.rad2deg(2.*np.arcsin(np.linalg.norm(v1-v2)/2.))*3600.
                rec['dr4_sep']=sep
                if sep>8.:tags.append('DR4_match')
            if num(q['ruwe'])>1.4 or num(q['ipd_frac_multi_peak'])>=5.:tags.append(f'DR{k}_warning')
            for tab in ['vari_eclipsing_binary','nss_two_body_orbit']:
                h=alias+'.'+tab;s=d.get(h,b.get(h))
                hit=sum(x['source_id']==sid for x in s['rows']);rec[h]=hit
                if hit:tags.append(h)
        rec['warnings']=' '.join(tags);summary.append(rec)
    write(T/'warnings.csv',summary)
    print('unflagged',sum(not x['warnings']for x in summary),'flags',Counter(q for v in summary for q in v['warnings'].split()))
    print('largest dr4 sep',max(x['dr4_sep']for x in summary))
    for x in summary:
        if x['warnings']:print(x['tic'],x['warnings'])
if __name__=='__main__':build()
