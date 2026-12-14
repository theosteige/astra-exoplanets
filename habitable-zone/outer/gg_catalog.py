"""Public orbital/stellar summaries from individual NASA literature solutions only."""
from nv_base import *
U=Path('harpn649')
def run():
    key=U/'ephemerides.json';file=U/'ephemerides.csv'
    if key.exists()or file.exists()or(U/'allocation.json').exists():raise ValueError('already done')
    fields='hostname hip_name tic_id gaia_dr3_id pl_name pl_orbper pl_orbpererr1 pl_tranmid pl_tranmiderr1 pl_orbtper pl_orbeccen pl_orblper pl_rvamp pl_bmasse st_teff st_rad st_mass st_rotp pl_refname'.split()
    u='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    query='select '+','.join(fields)+" from ps where hostname='GJ 649'"
    h,b=get(u,dict(query=query,format='csv'),timeout=55)
    if h.get('status')==200:
        t=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if not t or any(list(x)!=fields or x['hostname']!='GJ 649'for x in t):raise ValueError('projection')
        write(file,t);h['rows']=len(t);h['out']=dig(file)
    jwrite(key,h)
    print(h.get('status'),h.get('rows'))
if __name__=='__main__':run()
