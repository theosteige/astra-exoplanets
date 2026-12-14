"""CORALIE public archive labels, spans, grouped observing-night counts and mean pointings."""
from co_query import *
SEL="instrument_name='CORALIE' and obs_collection='CORALIE' and dataproduct_type='spectrum' and calib_level=2 and (obs_release_date is null or obs_release_date <= '2026-12-13')"
def run():
    assert read(C/'categories.csv')[0]['n']=='65502'
    columns='target_name,count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec,min(s_ra) as rlo,max(s_ra) as rhi,min(s_dec) as dlo,max(s_dec) as dhi'
    req="SELECT "+columns+" FROM ivoa.ObsCore WHERE "+SEL+" GROUP BY target_name"
    if not (C/'grouped.json').exists()or (C/'grouped.csv').exists():a=derived('grouped',req)
    else:a=[]
    if not a:
        time.sleep(1.3)
        a=derived('grouped_n',req.replace('count(distinct floor(t_min-0.5)) as nights,',''))
    n=sum(int(x['n'])for x in a)
    print(len(a),n,[(x['target_name'],x['n'],x.get('nights'))for x in sorted(a,key=lambda y:-int(y['n']))[:10]])
if __name__=='__main__':run()
