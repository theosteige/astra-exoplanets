"""Use only parent-supplied static Gaia stellar data. No RV or epoch astrometry."""
from dt_power import *
from nv_roster import hz
def run():
    f=ROOT/'astra-exoplanets/habitable-zone/reports/static_nss/performance.json'
    g=U/'priority'/'stellar.json'
    if g.exists():raise ValueError('existing')
    d=json.loads(f.read_bytes());star=read(U/'stars.csv')[0]
    rows=d['catalogues']['NearestStarsDynamics']['matches']['gl445']
    assert all(str(z['source_id'])==str(z['dr3_source_id'])==star['source_id']and z['hip']==57544 for z in rows)
    assert {k for k in rows[0]}<=set('source_id designation common_name model_type sys multiplicity simbad gliese dr3_source_id hip objtype sptype distance_pc mass radius teff'.split())
    assert len({(z['mass'],z['radius'],z['teff'])for z in rows})==1
    r=rows[0];zones=hz(r['radius'],r['mass'],r['teff'])
    jwrite(g,dict(source='reports/static_nss/performance.json',digest=dig(f),rows=rows,periods=zones.tolist(),n_candidates=d['catalogues']['GaiaExoplanetCandidates']['total'],n_matched=len(d['catalogues']['GaiaExoplanetCandidates']['matches']['gl445'])))
    print(zones.tolist())
if __name__=='__main__':run()
