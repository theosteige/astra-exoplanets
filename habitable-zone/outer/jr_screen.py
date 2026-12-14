"""Supplemental non-time checks on alternate names and SPIRou visits already assigned."""
from jr_dates import *
from uf_prior import report
from nv_roster import hz,K
def prior():
    f=J/'aliases_simbad.json'
    if LOCK.exists()or f.exists():raise ValueError('prior')
    v=next(x for x in read(J/'stars.csv')if x['hostname']==HOST)
    p=read('spirou/public/simbad_h.csv.gz')
    ids=sorted({a.strip()for q in p if q['oid']=='1292969'for a in q['ids'].split('|')})
    ids+=[' '.join(a.split())for a in ids]
    ids=sorted(set(ids)|{'J22231-176','471012250','GJ4274','GJ 4274','LHS3799','LHS 3799','LP820-12','LP 820-12','L788-34','L 788-34','LTT9001','LTT 9001'})
    assert {'TIC 12652442','TIC 471012250','Gaia DR3 '+v['source_id']}<=set(ids)
    x=report([v],{v['tic']:ids});jwrite(f,x);print(len(ids),len(x['sources']),len(x['hits'][v['tic']]))
def summary():
    f=J/'initial_geometry.csv'
    if LOCK.exists()or f.exists():raise ValueError('locked')
    vv=[]
    for k in read(J/'stars.csv'):
        params={
          'GJ 4274':(60,50,5.2,'Earlier exact D/R assignments before matching published series, published residual scale'),
          'Gl 410':(127,157,7.0,'Two unverified row totals with illustrative scale and published single-planet K error 0.70 m/s'),
          'Gl 388':(122,74,8.,'51 HARPS + 71 SOPHIE vs 74 SPIRou, illustrative active star scale'),
          'AU Mic':(172,344,20.,'Two optical facilities vs SPIRou, exclude duplicate reductions, illustrative'),
          'GJ 1148':(76,104,4.,'IR program plus two-giant architecture, optimistic scale'),
          'TOI-4860':(74,42,16.2,'Illustrative split of all 116 at smaller published precision'),
          'LTT 1445 A':(136,85,3.,'Joint releases before deduplication, illustrative'),
          'Ross 176':(63,35,3.,'Hypothetical split, illustrative')}
        nd,nt,s,why=params[k['hostname']]
        q=dict(host=k['hostname'],nd=nd,nt=nt,scale=s)
        for n,key in [(nd,'D'),(nt,'T')]:
            for mass in (3,10):
                q[key+str(mass)]=num(k['K'+str(mass)])*np.sqrt(n/2)/s
        vv.append(dict(q,assumption=why))
    write(f,vv)
if __name__=='__main__':prior();summary()
