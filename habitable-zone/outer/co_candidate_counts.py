"""Public HARPS/ESPRESSO aggregate sky search. Grouped counts and spans without dates."""
from co_overlap import *
import co_query as base
def marked():
    tab={x['target']:x for x in read(C/'other.csv')}
    return [s for s in isolated()if max(map(int,list(tab[s['target_name']].values())[2:]))>=35]
def selection(a):
    conds=['1=CONTAINS(POINT(\'ICRS\',s_ra,s_dec),CIRCLE(\'ICRS\',%.7f,%.7f,%.6f))'%(num(s['ra']),num(s['dec']),120./3600.) for s in a]
    return "instrument_name in ('HARPS','ESPRESSO') and dataproduct_type='spectrum' and calib_level>=2 and (obs_release_date is null or obs_release_date <= '2026-12-13') and ("+' or '.join(conds)+")"
def query_group(a):
    return "SELECT instrument_name,obs_collection,target_name,count(*) as n,count(distinct floor(t_min-0.5)) as nights,max(t_min)-min(t_min) as span,avg(s_ra) as ra,avg(s_dec) as dec FROM ivoa.ObsCore WHERE "+selection(a)+" GROUP BY instrument_name,obs_collection,target_name"
def run():
    rows=marked();assert len(rows)==34
    out=[]
    for j in range(0,len(rows),7):
        a=rows[j:j+7];tag='other_obs_%02d'%j
        d=base.derived(tag,query_group(a))
        if not d:break
        for x in d:
            dist=[np.linalg.norm(sky(x)-sky(z))*206265. for z in a]
            i=int(np.argmin(dist))
            if dist[i]>120.1:raise ValueError('ambiguous archive mean position')
            out.append(dict(target=a[i]['target_name'],**x,sep=round(float(dist[i]),3)))
        print(j,len(d),sum(int(x['n'])for x in d),flush=True)
        time.sleep(1.75)
    if out:write(C/'joint.csv',out)
if __name__=='__main__':run()
