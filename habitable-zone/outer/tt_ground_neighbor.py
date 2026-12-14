"""Static TIC coordinates only for the science host and conflicting filename ID."""
from tt_ground_metadata import *
def run():
    check_forecast()
    ids=['332477926','332477928']
    data=dict(service='Mast.Catalogs.Filtered.Tic.Rows',params=dict(columns='ID,GAIA,ra,dec,Tmag,pmRA,pmDEC,disposition,duplicate_id',filters=[dict(paramName='ID',values=ids)]),format='json',pagesize=10,page=1)
    a=requests.get('https://mast.stsci.edu/api/v0/invoke',params=dict(request=json.dumps(data,separators=(',',':'))),timeout=(12,50));a.raise_for_status()
    rows=a.json()['data'];assert sorted(str(r['ID'])for r in rows)==ids
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    c=SkyCoord([float(z['ra'])for z in rows],[float(z['dec'])for z in rows],unit=u.deg)
    q=dict(url=a.url,utc=datetime.now(timezone.utc).isoformat(),sha256=hashlib.sha256(a.content).hexdigest(),rows=rows,sep_arcsec=c[0].separation(c[1]).arcsec)
    (G/'neighbor.json').write_text(json.dumps(q,indent=2,sort_keys=True)+'\n')
    print(q['rows'],q['sep_arcsec'])
if __name__=='__main__':run()
