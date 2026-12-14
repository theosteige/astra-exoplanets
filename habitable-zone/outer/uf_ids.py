"""Cross-identify all target aliases and catalogue footprints. No observation requests."""
from uf_prior import *
from uf_guard import positions,DATES
from nv_roster import hz
ROUTE=Q/'roles.csv';CTR={166184428:[11,38],44898913:[4,5,31,32]}
SCI={401429806,411236885,459786420,136991891,188584683,9166867,9527978,155576652,147473283,4243390}
def acquire_aliases():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    selected=[r for r in read(Q/'candidates.csv')if not r['veto']]
    fop={r['tic']:r for r in read(Q/'review.csv')}
    if set(fop)!={t['tic']for t in selected}or set(map(int,fop))!=SCI:raise ValueError('selection')
    extra={}
    for r in selected:
        a=fop[r['tic']]
        if a['matched']!='True'or a['labels']!='TIC v8.2'or any(int(a[k])for k in ('files','planets','toi','ctoi')):raise ValueError('FOP')
        names=a['identifiers'].split(', ')
        if not {'TIC '+r['tic'],'2MASS J'+r['tm'],'Gaia DR3 '+r['source_id'],'Gaia DR2 '+r['gaiaDR2']}<=set(names):raise ValueError('identity')
        remain=[s.rsplit(' ',1)[-1]for s in names if not s.startswith(('TIC ','Gaia ','2MASS '))]
        extra[r['tic']]=remain
    result=report(selected,extra)
    if any(result['hits'].values()):raise ValueError('alias review '+repr(result['hits']))
    jwrite(Q/'supplement.json',result)
    index=Path('../ttv/ridge/controls/index.json')
    controls=[x for x in json.loads(index.read_bytes())if int(x['tic'])in CTR]
    if {int(t['tic']):list(map(int,t['visits']))for t in controls}!=CTR:raise ValueError('controls')
    jwrite(Q/'controls.json',dict(retrospective=controls,parent=dig(index)))
    print('identities',len(selected),'extra aliases',sum(map(len,extra.values())),'controls',len(controls))
def enroll():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    a=read(Q/'provisional.csv')
    cand=[r for r in read(Q/'candidates.csv')if not r['veto']]
    static=read(REF/'geo_visits.csv.gz')
    sky=[];visits=[]
    for u in cand:
        t=a[int(u['rank'])-1]
        if t['source_id']!=u['source_id']:raise ValueError('roster')
        pin,pgh,pmax,pout=hz(num(t['radius']),num(t['mass']),num(t['teff']))
        sky.append(dict(t,**u,inner=pin,runaway=pgh,maximum=pmax,outer=pout))
        e=[z for z in static if z['source_id']==t['source_id']]
        d=list(map(int,t['learn'].split(',')));h=list(map(int,t['reserve'].split(',')))
        if len(d)!=2 or len(h)!=1 or sorted(int(z['sec'])for z in e)!=d+h:raise ValueError('sectors')
        visits.extend(dict(tic=u['tic'],source_id=u['source_id'],sector=z['sec'],camera=z['cam'],ccd=z['ccd'],role='D'if int(z['sec'])in d else'T',control_sha='')for z in e)
    for r in json.loads((Q/'controls.json').read_bytes())['retrospective']:
        for sec,t in r['visits'].items():visits.append(dict(tic=r['tic'],source_id=r['star']['source_id'],sector=sec,camera=t['camera'],ccd=t['ccd'],role='control',control_sha=t['sha256']))
    if len(sky)!=10 or len(visits)!=36 or min(num(u['min_sep'])for u in sky)<=400:raise ValueError('scope')
    f=pd.DataFrame(sky);u=positions(f)
    def dist(tab):
        return 206264.80625*np.min(cKDTree(positions(tab)).query(u)[0])
    sep=dist(pd.DataFrame([dict(ra=290.3675443,dec=40.8013852)]))
    intra=206264.80625*np.min(cKDTree(u).query(u,k=len(DATES)+1)[0][:,-1])
    if min(sep,intra)<=400. or 122441907 in SCI:raise ValueError('separation')
    write(ROUTE,visits);write(Q/'roster.csv',sky)
    jwrite(Q/'mutual.json',dict(epoch_years=DATES.tolist(),min_sep=intra,other_kic=5615394,other_tic=122441907,other_ra=290.3675443,other_dec=40.8013852,other_sep=sep))
    print('minimum separation',round(intra,2),round(sep,2),'static yields',f[['mean16','mean20','mean23','mean25']].astype(float).sum().round(5).to_dict())
if __name__=='__main__':acquire_aliases();enroll()
