"""Resolve stellar aliases from SIMBAD's public identity tables alone."""
from kp_schema import *
def run():
    f=P/'identifiers.csv'
    if f.exists():return
    q="SELECT b.main_id,b.ra,b.dec,i.id FROM basic b JOIN ident n ON b.oid=n.oidref JOIN ident i ON n.oidref=i.oidref WHERE n.id IN ('HD 166620','HD 32147','HD 52711','HD 95735','HD 219134','GJ 3929','TOI-2274') AND (i.id like 'TIC %' OR i.id like 'HD %' OR i.id like 'HIP %' OR i.id like 'Gaia DR3 %')"
    d,b=get('https://simbad.cds.unistra.fr/simbad/sim-tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),36)
    if d.get('status')==200 and b.startswith(b'main_id,ra,dec,id'):
        f.write_bytes(b)
        print([(x['main_id'],x['id'])for x in read(f)if x['id'].startswith('TIC')])
    else:print('status',d.get('status'),d.get('error'),b[:95])
    jwrite(f.with_suffix('.json'),d)
if __name__=='__main__':run()
