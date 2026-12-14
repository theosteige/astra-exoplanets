"""A metadata-only TRAPPIST-South assessment. No dates or measurements."""
from tr_guard import *
PLANNED=[1,4,8,10,11,17,18,19,20,21,23,27,28,29,33,36,38]
PERMITTED={'../survey/stars.csv','../survey/hybrid/stars.csv.gz','extra-astra-exoplanets/habitable-zone/survey/stars.csv','mearth/active.csv.gz','mearth/stars.csv.gz','prior-TESS','previous-search-cohorts','previous-search-by-ID','extra-ttv/horizons/stars.csv.gz','extra-survey/automated.csv'}
EXCLUDED={9:'parent revisit',15:'spent parent test and GJ283 primary',26:'parent revisit',34:'LP888 held',37:'TRAPPIST-1 held',40:'VB10 K magnitude mismatch and RV history'}
def classify():
    a=read(R/'stars.csv');b=read(R/'overlaps.csv')
    if len(a)!=40 or len(read(R/'banks.csv'))<102:raise ValueError('incomplete')
    rows=[]
    for x in a:
        k=int(x['number']);issues=[]
        tags={r['bank']for r in b if r['number']==x['number']}
        if tags-PERMITTED:issues.append('additional reserve')
        if k in EXCLUDED:issues.append(EXCLUDED[k])
        if x['valid']!='1'or abs(num(x['k_gcns'])-num(x['kmag']))>.15:issues.append('identity')
        teff=num(x['temp']or x['mktemp']);mk=num(x['mk'])
        if not 2600.<=teff<=3900.:issues.append('temperature')
        if not num(x['ruwe'])<=1.4 or not num(x['ipd'])<=2 or num(x['binary'],0)>0:issues.append('astrometry')
        M,S=num(x['Mlit']),num(x['Rlit'])
        h=hz(S,M,teff)if not issues else [np.nan]*4
        warning='S5 automated TCE must be removed from any novelty consideration'if k==21 else ''
        rows.append(dict(number=k,name=x['name'],source_id=x['source_id'],tic=x['tic'],allowed=int(not issues),exclusion=' | '.join(issues),hits='|'.join(sorted(tags)),warning=warning,M=M,R=S,T=teff,pin=h[0],prun=h[1],pmax=h[2],pout=h[3]))
    got=[r['number']for r in rows if r['allowed']]
    if got!=PLANNED:raise ValueError(('selection',got))
    return rows
def save():
    tr_safe();data=classify();write(R/'scope.csv',data)
    q=[x for x in data if x['allowed']];print('eligible',len(q),len(PLANNED),round(min(x['pin']for x in q),2),round(max(x['pout']for x in q),2))
if __name__=='__main__':save()
