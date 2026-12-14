"""Deeper discovery pass for the best expected small-planet sensitivity.
Revisit only the original discovery prefixes and never re-rank sealed directions.
"""
from diagnose import *
from evaluate import frame
from collections import Counter
FOLDER=Path('tier_checks')
def category(r):
    zd,zh=r.discovery_z16,r.test_z16
    if min(zd,zh)>=3.70 or (min(zd,zh)>=3.1 and max(zd,zh)>=5.):return 'rocky'
    if r.lane=='pair' and zh>=2.90 and zd>=2.05:return 'pair'
    if zh>=2.75 and zd>=2.65 and zh+zd>=5.85:return 'long'
    return None
def execute(lo,hi):
    w=jobs();FOLDER.mkdir(exist_ok=True);counts=Counter();then=time.monotonic()
    for g,(r,args)in list(w.items())[lo-1:hi]:
        key=category(r);dst=FOLDER/f'{g}.json.gz'
        if key is None or dst.exists()or not(Path('scores')/dst.name).exists():continue
        if Path(f'forecasts/{g}.json').exists():continue
        q=fit_target(g,w,deep=True)
        q['class']=key;dump(q,dst);counts[key]+=1
        if sum(counts.values())%30==0:print('progress',r.survey_id,dict(counts),round(time.monotonic()-then,3),flush=True)
    print('Complete',dict(counts),round(time.monotonic()-then,3),flush=True)
def filters(cat):
    ok=[]
    for _,v in cat.iterrows():
        f=set(str(v['flags']).split())-{'-','strength','consistency','raw'}
        if v.n==2:
            if v.nsec!=2 or v.npos<2 or v.adjdrop<3.45 or v.chi>2.4 or v.seed_span<30:continue
            f.discard('thin')
        if f or not (v.period>=v.pv and v.period<=v.pe):continue
        if v.n>=3 and min(v.nsec,v.npos)<2:continue
        if v.n>=3 and(v.adjdrop<3.4 or v.adjsec<2.45):continue
        if v.adjusted<5.68 or v.pred_test_z<(3.0 if v.rp<=1.68 else 5.0):continue
        if v.rp>2.5:continue
        ok.append(v)
    return pd.DataFrame(ok)
def review():
    cat,c=frame(FOLDER);cat.to_csv('tier_all.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    sel=filters(cat)
    if len(sel)==0:print('no pass');return
    sel.to_csv('tier_promising.csv',index=False)
    print(c,len(cat),len(sel),flush=True)
    for sign in [1,-1]:
        for label,part in [('rocky',sel[sel.rp<=1.65]),('pair',sel[(sel.rp>1.65)&(sel.n==2)]),('long',sel[(sel.rp>1.65)&(sel.n>2)])]:
            d=part[part.sign==sign].drop_duplicates('source_id')
            print('CLASS',label,sign,len(d))
            if len(d):
                print(d[['survey_id','index','sign','tic','period','ratio','rp','flux','n','nsec','rank','adjusted','adjdrop','adjsec','pred_test_z','merit','flags']].head(10).round(2).to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)>1:execute(*map(int,sys.argv[1:]))
    review()
