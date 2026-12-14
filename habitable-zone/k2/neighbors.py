"""Query nearby Gaia DR3 sources and RUWE by sky position on the public ESA TAP service."""
from prep import get
from acquire import sample
from urllib.parse import urlencode
import sys,csv,io
def near(star,radius=60):
 q=f"""select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,bp_rp,non_single_star,duplicated_source,ipd_frac_multi_peak,astrometric_excess_noise,phot_variable_flag,
 distance(point('ICRS',ra,dec),point('ICRS',{star.ra},{star.dec}))*3600 as sep_arcsec
 from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{star.ra},{star.dec},{radius/3600:.10f})) order by sep_arcsec"""
 u='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=' '.join(q.split())))
 b=get(f'records/{star.epic}/gaia_{radius}.csv',u,retries=1)
 if not b:return []
 rows=list(csv.DictReader(io.StringIO(b.decode())))
 for a in rows[:6]:
  print(a['source_id'],*[a[k] for k in 'sep_arcsec phot_g_mean_mag bp_rp ruwe parallax non_single_star ipd_frac_multi_peak'.split()],flush=True)
 return rows
if __name__=='__main__':
 for key in sys.argv[1:]:near(sample()[int(key)])
