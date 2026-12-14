"""Publication metadata only. No per-exposure information."""
from nv_base import *
from dt_tables import fields
RO=Path('ropes');ROLES=['HD 176986','GJ 328']
VIZ='J/A+A/705/A252/'
def gather():
    if (RO/'time_lock.json').exists():raise ValueError('locked')
    for suffix in ['yararava','yararav1']:
        p=RO/(suffix+'.json')
        if p.exists():continue
        meta=fields(VIZ+suffix)
        print(suffix,len(meta['fields']),[x['key']for x in meta['fields']],flush=True)
        jwrite(p,meta)
        time.sleep(2.2)
    values=RO/'prior_orbits.csv';receipt=RO/'prior_orbits.json'
    if receipt.exists()or values.exists():raise ValueError('duplicate')
    cols='hostname hip_name tic_id gaia_dr3_id pl_name pl_orbper pl_orbpererr1 pl_tranmid pl_tranmiderr1 pl_orbtper pl_orbeccen pl_orblper pl_rvamp pl_bmasse st_teff st_rad st_mass st_rotp pl_refname'.split()
    sql='SELECT '+','.join(cols)+" FROM ps WHERE hostname IN ('HD 176986','GJ 328')"
    h,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=sql,format='csv'),55)
    if h.get('status')==200:
        t=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if sorted(set(x['hostname']for x in t))!=sorted(ROLES)or any(list(x)!=cols for x in t):raise ValueError('fields')
        write(values,t);h['rows']=len(t);h['out']=dig(values)
    jwrite(receipt,h);print('NEA',h.get('status'),h.get('rows'))
if __name__=='__main__':gather()
