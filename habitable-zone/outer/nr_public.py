"""Early public claims and host identity guard for the NIRPS sample, no data products."""
from nr_names import *
import tt_public,tt_reports
LIST=['GJ3379','GJ9066','LP938-71','TOI-210','TOI-756']
PUBN=N/'public'
def selected():
    a={x['target_name']:x for x in choose()}
    out=[]
    for i,h in enumerate(LIST):
        x=a[h];sim=[v for v in read(N/'simbad.csv.gz')if v['id']=='Gaia DR3 '+x['source_id']or v['id']=='2MASS J'+x['tm']]
        assert len(sim)==2 and len({r['oid']for r in sim})==1
        z=sim[0];aliases=z['ids'].split('|')
        tics=set(x['tic'].split())|{v.split()[-1]for v in aliases if v.startswith('TIC ')}
        assert x['tic']in tics and all(k.isdigit()for k in tics)
        out.append(dict(x,id='n%02d'%i,role='science'if i<3 else'control',simbad=z['main_id'],sptype=z['sp_type'],aliases=z['ids'],all_tics=' '.join(sorted(tics))))
    return out
def run():
    lock();PUBN.mkdir(exist_ok=True);z=selected();write(N/'scope.csv',z)
    f=PUBN/'claims.json';report=raw(f)if f.is_file()else {};objects=[]
    for r in z:
        for tic in r['all_tics'].split():
            if tic not in report:
                try:v=tt_public.project(tic)
                except Exception as e:
                    print(type(e).__name__,tic,flush=True)
                    if '429'in str(e):return
                    continue
                report[tic]=dict(star=r['target_name'],**v);jwrite(f,report);time.sleep(1.3)
            v=report[tic]
            print(r['target_name'],tic,v['source'],v['files'],[k['per']for k in v['planet_parameters']][:6],flush=True)
        for tic in r['all_tics'].split():
            aliases={*r['aliases'].split('|'),r['target_name'],r['simbad'],*report.get(tic,{}).get('host','').split(', ')}
            objects.extend(dict(tic=tic,name=k)for k in sorted(aliases)if k)
    write(PUBN/'objects.csv',objects)
    path=H/'data/index/events.parquet';ids={int(q['tic'])for q in objects};fields=['tceid','tic','period','period_err','table']
    data=pq.read_table(path,columns=fields,filters=[('tic','in',list(ids))],use_threads=False).to_pylist()
    if data:write(PUBN/'tces.csv',data)
    jwrite(PUBN/'tces.json',dict(projection=fields,utc=now(),rows=len(data),targets=sorted(ids)))
    if not (PUBN/'reports.json').exists():
        tt_reports.V=PUBN
        tt_reports.run()
if __name__=='__main__':run()
