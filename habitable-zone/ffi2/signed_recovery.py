"""Retrospective common-exposure veto on both signs of the original discovery shortlist.
This never reads any held-out data. It is a stress diagnostic and does not tune forecasts.
"""
import detector as det
from excursions import assess
from diagnose import *
from pathlib import Path
import gzip
def readq(p):return json.loads(gzip.decompress(p.read_bytes()))
def audit():
    folder=Path('signed_detector');folder.mkdir(exist_ok=True)
    work=jobs();pool=det.pool(work,6785)
    old={int(r.source_id):r for r in pd.read_csv(F/'cohort.csv',usecols=['source_id','ra','dec','tmag']).itertuples()}
    out=[]
    for label,f,mt in [('primary','summary.csv.gz',0.),('cross','cross_summary.csv.gz',6.3)]:
        camera=folder/label;camera.mkdir(exist_ok=True)
        table=pd.read_csv(f)
        chosen=table[(table.period>=table.pv)&(table.period<=table.pe)&(table.rp<=2.5)&
                     (table.n>=3)&(table.nsec>=2)&(table['flags']=='-')&(table.merit>=mt)].drop_duplicates(['source_id','sign'])
        def choose(g,tag='scores'):
            return saved(g,'cross_checks'if label=='cross' and tag=='checks'else tag)
        det.saved=choose
        for entry in chosen.itertuples(index=False):
            g=entry.source_id;t=entry.index
            assert list(work)[entry.survey_id-1]==g
            v=choose(g,'checks')['tests'][t];assert abs(v['period']-entry.period)<1.e-7
            cache=camera/f'{g}_{t}.json.gz'
            if not cache.exists():det.test(entry.survey_id,t,work,pool,old,camera)
            test=readq(cache);assert test['period']==v['period']
            _,_,cs=load(g,work);a=assess(data_for(cs),v)
            shared=set(test['shared']);flare={q['cycle']for q in a['events']if q['veto']}
            ev=np.array(v['events']);new=total(ev[~np.isin(ev[:,1],list(shared|flare))])
            out.append(dict(screen=label,survey_id=entry.survey_id,source_id=g,tic=entry.tic,sign=v['sign'],index=t,period=v['period'],
                      merit=entry.merit,adjusted=entry.adjusted,n=len(ev),nshared=len(shared),nexcursion=len(flare),clean=not(shared|flare),
                      left=new['n'],adjusted_after=new['z']/v['scale'],drop_after=new['drop']/v['scale'],source_sha256=sha(cache)))
        print('COMPLETE',label,len(chosen),flush=True)
    df=pd.DataFrame(out);df.to_csv('signed_detector.csv',index=False)
    print(df.groupby(['screen','sign']).agg(n=('clean','size'),clean=('clean','sum'),camera=('nshared',lambda x:sum(x>0)),opposite=('nexcursion',lambda x:sum(x>0))).to_string())
if __name__=='__main__':audit()
