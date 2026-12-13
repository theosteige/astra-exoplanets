"""Public ESA DR3 and DR4 source metadata only. This does not query epoch measurements."""
from public_records import fetch,R,stamp,urlencode,Path,csv,io,json,sys
import time
def tap(t,dr,query,tab):
    u='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
    fn=R/str(t)/f'gaia{dr}_{tab}.csv'
    b=fetch(fn,u)
    if b is None:return
    a=list(csv.DictReader(io.StringIO(b.decode())))
    if not b'source_id'in b.splitlines()[0]:raise ValueError('missing source id')
    return a
def cone(t,radius=120.):
    with open('survey/stars.csv')as f:r=next(q for q in csv.DictReader(f)if int(q['tic'])==t)
    ra=float(r['ra16']);de=float(r['dec16'])
    for dr in [3,4]:
        query=f"select top 350 * from gaiadr{dr}.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},{radius/3600.})) order by phot_g_mean_mag"
        a=tap(t,dr,query,'cone')
        if a is None:continue
        print(t,dr,'sources',len(a),flush=True)
        for x in a[:5]:
            print(*(x.get(k)for k in 'source_id ra dec parallax ruwe phot_g_mean_mag non_single_star phot_variable_flag'.split()),flush=True)
        match=next((c for c in a if c['source_id']==r['source_id']),None)
        if not match:continue
        if match.get('non_single_star','')not in ['0','','False',None]or float(match.get('ruwe')or 1.0)>1.25:
            for tab in ['nss_two_body_orbit','nss_acceleration_astro']:
                m=tap(t,dr,f"select * from gaiadr{dr}.{tab} where source_id={int(r['source_id'])}",tab)
                print(t,dr,tab,len(m)if m is not None else 'unknown',flush=True)
        time.sleep(.5)
if __name__=='__main__':
    for t in sys.argv[1:]:cone(int(t))
