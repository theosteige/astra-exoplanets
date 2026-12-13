"""Retrieve time series for the proposed target and 63-arcsec star at IRSA."""
from tic425_skymapper import *
import requests,gzip,datetime
from httpdata import save,sha
from urllib.parse import urlencode
DATA=BASE/'irsa';DATA.mkdir(exist_ok=True)
def fetch(tag,url,params):
    p=DATA/(tag+'.csv.gz')
    if p.is_file():return pd.read_csv(p)
    r=requests.get(url,params=params,timeout=(15,380))
    print(tag,r.status_code,len(r.content),str(r.text[-350:] if r.content.lstrip().startswith(b'<') else r.text[:96]),flush=True)
    if r.status_code in (429,503):raise SystemExit('pause IRSA requests')
    if tag.startswith('gator') and r.content.lstrip().startswith(b'<'):
        import xml.etree.ElementTree as ET
        from astropy.io import ascii
        tree=ET.fromstring(r.content)
        link=tree.find('.//outASCII')
        if link is None:print(str(r.text)[:540]);return
        location=link.text.strip()
        assert location.startswith(('https://irsa.ipac.caltech.edu:443/workspace/','https://irsa.ipac.caltech.edu/workspace/'))
        d=requests.get(location,timeout=90);d.raise_for_status()
        print(tag,'result',len(d.content),str(d.text[:145]),flush=True)
        save(p.with_suffix('.tbl'),d.content)
        df=ascii.read(d.text,format='ipac').to_pandas()
        assert 'mjd'in df and len(df)>0
        x=df.to_csv(index=False).encode()
        save(p,gzip.compress(x));save(p.with_suffix('.gz.json'),json.dumps(dict(url=r.url,source=location,
           sha256=sha(x),rawsha=sha(d.content),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),n=len(df)),indent=2).encode())
        return df
    if not r.ok or r.content.lstrip().startswith((b'<',b'ERROR')):return
    df=pd.read_csv(io.BytesIO(r.content))
    if 'mjd' not in df.columns:return
    save(p,gzip.compress(r.content))
    save(p.with_suffix('.gz.json'),json.dumps(dict(url=r.url,sha256=sha(r.content),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),n=len(df)),indent=2).encode())
    return df
def get(tag):
    z=sources().iloc[[0,135]]
    base='https://irsa.ipac.caltech.edu/'
    if tag=='ztf':
        fetch(tag,base+'cgi-bin/ZTF/nph_light_curves',dict(POS='CIRCLE 286.073115744 -32.354282196 0.021',FORMAT='csv'))
        return
    if tag in ('gatora','gatorb'):
        r=z.iloc[int(tag=='gatorb')]
        fetch(tag,base+'cgi-bin/Gator/nph-query',dict(catalog='neowiser_p1bs_psd',spatial='Cone',objstr=f'{r.ra:.7f} {r.dec:.7f}',radius='4',radunits='arcsec',outfmt=6,selcols='ra,dec,mjd,w1mpro,w1sigmpro,w1rchi2,w2mpro,w2sigmpro,w2rchi2,ph_qual,cc_flags,qual_frame,saa_sep,moon_masked'))
        return
    fields='ra,dec,mjd,qual_frame,qi_fact,cc_flags,ph_qual,saa_sep,moon_masked,w1mpro,w1sigmpro,w1rchi2,w2mpro,w2sigmpro,w2rchi2'
    if tag=='allwise':fields='ra,dec,mjd,w1mpro_ep,w1sigmpro_ep,w2mpro_ep,w2sigmpro_ep'
    elif tag=='old':fields='ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,ph_qual,cc_flags'
    elif tag=='simple':fields='ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,ph_qual,cc_flags'
    table=dict(neo='neowiser_p1bs_psd',simple='neowiser_p1bs_psd',allwise='allwise_p3as_mep',old='allsky_4band_p1bs_psd')[tag]
    conditions=['1=CONTAINS(POINT(\'ICRS\',ra,dec),CIRCLE(\'ICRS\',%.9f,%.9f,0.0011))'%(r.ra,r.dec)for r in z.itertuples()]
    sql=f'SELECT TOP 20000 {fields} FROM {table} WHERE '+conditions[0].replace('0.0011','0.020')
    fetch(tag,base+'TAP/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
if __name__=='__main__':
    for k in sys.argv[1:]:
        try:get(k)
        except Exception as e:print(str(e)[:150])
        time.sleep(1.5)
