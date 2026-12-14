"""Table descriptions and public row counts only under the same schema-only adapter."""
from jr_shortlist import *
import xm_counts
def selected():
    fallback=['J/A+A/670/A139','J/A+A/692/A138','J/A+A/684/A9','J/A+A/708/A207']
    return sorted(set([x['catalog']for x in read(J/'shortlist.csv')if x['prior_max']=='0' and int(x['score'])>=5 and x['catalog']not in ['J/ApJ/931/L15','J/AJ/167/89','J/A+A/688/A211']]+fallback))
if __name__=='__main__':
    if(J/'time_lock.json').exists():raise ValueError('sealed')
    xm_counts.XM=J;xm_counts.query('catalogs',selected())
