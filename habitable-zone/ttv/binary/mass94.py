"""Read exact published NSS orbit summaries, no observational values or transit epochs."""
from nss import *
def run():
 rows=[json.loads(p.read_bytes())for p in D.glob('Nss*json')if json.loads(p.read_bytes())['exact']]
 assert len(rows)==1
 q=rows[0];assert {str(v['source_id'])for v in q['exact']}=={'2119602202081351168'}
 fields=['source_id','solution_type','period','period_error','eccentricity','eccentricity_error','inclination','inclination_error','mass_ratio','mass_ratio_error']
 v=meta(q['source'],q['size'],q['etag'],'K94_summary',fields)
 if 'exact'in v:print(v['exact'])
if __name__=='__main__':run()
