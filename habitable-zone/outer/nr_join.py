"""Assign measurement-free safety flags by night, source, and product before any split."""
from nr_history import *
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
iers.conf.auto_download=False
DIGEST='457e653d5099589e0e3dca6579e39035628376cbbbc9bee2bf7fe05acfe91b96'
def bary(t,pts):
    utc=Time(t,format='mjd',scale='utc');b=utc.tdb
    r=get_body_barycentric('earth',b,ephemeris='builtin').xyz.to_value('au').T
    return b.jd+np.sum(r*pts,axis=1)*499.00478384/86400.
def protected():
    z=raw(DATES/'earlier.json')
    if z['lock']!=DIGEST or z['output']!=dig(DATES/'earlier.csv.gz')or z['ids']!=dig(DATES/'prior_ids.csv.gz'):raise ValueError('combination guard')
    legacy=read(DATES/'earlier.csv.gz')
    assert len(legacy)==2*41+108+159
    codeESO={r['adp']for r in read(DATES/'prior_ids.csv.gz')}
    codeSP={r['key']for r in read(SP/'epochs/previous.csv.gz')}
    science=read(SP/'allocation.csv.gz')
    codeSP.update(r['key']for r in science)
    held={int(r['night'])for r in science if r['decision']=='R'}
    current_d={int(r['night'])for r in science if r['decision']=='D'}
    if held&current_d:raise ValueError('existing overlap')
    out=[];audit=[];seen=set()
    for sel in allowed(DIGEST):
        id=sel['id'];main=id[:3];star=LIST[int(main[-1])]
        path=DATES/(id+'.csv.gz');meta=raw(DATES/(id+'.json'))
        if meta['lock']!=DIGEST or meta['output']!=dig(path):raise ValueError('time source')
        a=read(path);check(a,sel)
        sp=sel['type']=='CADC'
        x=next(r for r in selected()if r['id']==main)
        prior=np.array([num(r['approx_jd'])for r in legacy if r['id']==main])
        k1,k2=('mjd_start','mjd_end')if sp else('t_min','t_max')
        mjd=np.array([.5*(num(r[k1])+num(r[k2]))for r in a]);nd=np.floor(mjd if sp else mjd-.5).astype(int)
        yr=[2000.+(t-51544.5)/365.25 for t in mjd]
        pts=np.array([pos(x,k)for k in yr]);bjd=bary(mjd,pts)
        for i,r in enumerate(a):
            night=nd[i];inst='SPIRou'if sp else r['instrument_name']
            uid=sp_time.product(r['uri'])if sp else key(r['dp_id'])
            pt=sky(r)if sp else sky(dict(ra=r['s_ra'],dec=r['s_dec']))
            sep=dist(pts[i],pt)
            if uid in seen:raise ValueError('duplicate across selectors')
            seen.add(uid)
            reasons=[]
            if uid in (codeSP if sp else codeESO):reasons.append('known-product')
            if sep>45.:reasons.append('pointing')
            delta=np.min(abs(prior-bjd[i]))if len(prior)else np.inf
            if delta<1.:reasons.append('earlier-near-night')
            if not sp and r['instrument_name']=='NIRPS'and('S1D_FINAL_A'not in r['obs_creator_did'].upper()or 'TRUNCAT'in r['obs_creator_did'].upper()):reasons.append('producer')
            if sp and night in held:reasons.append('prior-IR-reserve-night')
            own='D'if sp and night in current_d else 'R'if sp and night in held else ''
            out.append(dict(id=main,star=star,archive=sel['type'],instrument=inst,uid=uid,mjd=round(mjd[i],9),bjd=round(bjd[i],8),night=int(night),chile=int(np.floor(mjd[i]-.5)),sep=round(sep,4),past_days=round(delta,5)if np.isfinite(delta)else'',
                              ir=own,reason=' '.join(reasons),role='protected'if sp else'consider'if not reasons else'exclude'))
        for inst in sorted(set(z['instrument']for z in out if z['id']==main and z['archive']==sel['type'])):
            q=[z for z in out if z['id']==main and z['instrument']==inst]
            ids={w['night']for w in q};kept=[w for w in q if not w['reason']]
            audit.append(dict(star=star,instrument=inst,public=len(q),total_nights=len(ids),kept=len(kept),kept_nights=len(set(w['night']for w in kept)),prior_match=sum('known-product'in w['reason']for w in q),
                near_legacy=sum('earlier-near-night'in w['reason']for w in q),min_sep_legacy=min((num(w['past_days'])for w in q if w['past_days']!=''),default=''),
                max_angle=max(num(w['sep'])for w in q),irD=sum(w['ir']=='D'for w in q),irR=sum(w['ir']=='R'for w in q),occupied=len(set(w['night']for w in q if w['ir']))))
    assert len(out)==1143
    return out,audit
def run():
    out,audit=protected();write(N/'safety.csv.gz',out);write(N/'checked_nights.csv',audit)
    print([(x['star'],x['instrument'],x['kept_nights'],x['prior_match'],x['max_angle'])for x in audit])
    print(Counter(z['reason'] for z in out))
if __name__=='__main__':run()

