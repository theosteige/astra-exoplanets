"""Retrieve the public K2 targeting catalogue, stellar cross-match and previous dispositions."""
from prep import *
from urllib.parse import urlencode
BASE='https://exoplanetarchive.ipac.caltech.edu/'
def catalog():
 p=ARCH/'k2pandc.csv'
 get(p.name,BASE+'TAP/sync?query=select%20%2A%20from%20k2pandc&format=csv')
 return p,json.loads(p.with_suffix('.csv.json').read_text())
def obtain():
 get('nasa_k2.csv',BASE+'cgi-bin/nstedAPI/nph-nstedAPI?table=k2targets&format=csv&select=epic_number,tm_name,k2_campaign_str,k2_kepmag,k2_teff,k2_rad,k2_mass,k2_kmag,k2_dist,rastr,decstr&where=k2_type=%27STAR%27%20and%20k2_kepmag%3C19')
if __name__=='__main__':obtain();catalog()
