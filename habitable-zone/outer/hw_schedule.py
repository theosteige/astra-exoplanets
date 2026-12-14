"""Classify fixed date-only sources against both the original guard and the full archive receipt."""
from hw_dates import *
import hw_power
FROZEN='e4db104e507a133861f172ea6e0081045a1f383c5773322c96386a9f62826959'
OUT=HW/'timing'
def checked():
    m=verify(FROZEN);data={}
    for q in m['selectors']['projections']:
        k=q['id'];p=DATES/(k+'.csv.gz');j=json.loads((DATES/(k+'.json')).read_bytes())
        if dig(p)!=j['projected']or j['registration']!=FROZEN:raise ValueError('calendar')
        z=read(p)
        if len(z)!=j['rows']or len(z)!=(q['n']or 1285)or any(list(x)!=q['columns']for x in z):raise ValueError('scope')
        data[k]=z
    aux=json.loads((HW/'history_extra.json').read_bytes())
    if aux['receipt']['sha256']!='bc60be32cdbab7b27bdb682ad847c41480d8c91dc174af246e764bbb809358fa':raise ValueError('full receipt')
    return data
def nearest(t,arr):
    s=np.sort(arr);i=np.searchsorted(s,t)
    return np.minimum(abs(t-s[np.clip(i-1,0,len(s)-1)]),abs(t-s[np.clip(i,0,len(s)-1)]))
def rows(q):
    x=[]
    for k in q:
        for r in q[k]:
            if k=='cls':instrument='HIRES-post';ident=r['ObID'];jd=num(r['BJD'])
            elif k=='bank':instrument='HARPS';ident=r['recno'];jd=num(r['BJD'])
            elif k=='har':instrument='HARPS';ident=r['adp_dpid'];jd=num(r['drs_bjd'])
            elif k=='dace':instrument='ESPRESSO';ident=r['spectrum_id'];jd=num(r['obs_start_mjd'])+2400000.5
            elif k=='spores':instrument=r['Inst'];ident=r['recno'];jd=num(r['BJD'])
            elif k in ['p3har','p3es','eso']:
                instrument=r.get('instrument_name','HARPS'if k=='p3har'else'ESPRESSO')
                ident=r['obs_publisher_did'].split('?')[-1];jd=num(r['t_min'])+2400000.5+num(r['t_exptime'],0.)/172800.
                if k=='eso'and(ident!=r['dp_id']or r['obs_release_date'][:10]>'2026-12-13'):raise ValueError('product')
            else:raise ValueError('scope')
            if not (ident and 2445000.<jd<2461510.):raise ValueError('jd')
            x.append(dict(source=k,instrument=instrument,product=ident,jd=jd,night=int(jd)))
    return x
def run():
    x=checked();v=rows(x)
    earlier={'cls','bank','har'}
    original=[r['jd']for r in v if r['source']in earlier]
    original+=[2400000.5+num(r['mjd_obs'])for r in x['har']]
    final=original+[r['jd']for r in v if r['source']=='spores']
    retained={r['adp_dpid']for r in x['har']}
    a=np.array([y['jd']for y in v])
    orig=nearest(a,original);full=nearest(a,final)
    for q,y,z in zip(v,orig,full):
        exact=int(q['product']in retained)
        q.update(original_days=y,adjusted_days=z,ID_in_old_HARPS=exact,prior_1d=int(y<=1.02 or exact),full_prior_1d=int(z<=1.02 or exact))
    # A single observing date shared across instruments counts once when measuring test opportunities.
    special=sorted(y['jd']for y in v if y['source']in ('dace','p3har','p3es','eso')and not y['full_prior_1d'])
    new=0 if not special else 1+int((np.diff(special)>.55).sum())
    groups=defaultdict(list)
    for x0 in v:groups[x0['source'],x0['instrument']].append(x0)
    result=[]
    for (k,i),g in sorted(groups.items()):
        def n(flag):return len(set(y['night']for y in g if not y[flag]))
        result.append(dict(table=k,inst=i,n=len(g),nights=len(set(y['night']for y in g)),stored_id_matches=sum(y['ID_in_old_HARPS']for y in g),clear_pre_receipt=n('prior_1d'),clear_post_receipt=n('full_prior_1d')))
    # The fixed BJD-floor binning identifies 461 instrument-days. Australia
    # crosses that boundary at night. Use a single 0.55-day contiguity rule
    # for all sites, preserving both tallies and every original identifier.
    def binning(arm,items):
        bins=defaultdict(list);last={}
        for q in sorted(items,key=lambda r:r['jd']):
            k,t=q['instrument'],q['jd']
            n,prev=last.get(k,(0,-np.inf))
            n+=int(t-prev>.55);last[k]=(n,t)
            bins[k,n].append(t)
        return [dict(arm=arm,instrument=i,group=int(n),count=len(j),jd=np.mean(j))for(i,n),j in sorted(bins.items())]
    old=binning('D',[r for r in v if r['source']=='spores'])
    fresh=binning('R',[r for r in v if r['source']=='eso'and not r['full_prior_1d']])
    if len(old)!=463:raise ValueError('nightly total '+str(len(old)))
    power,controls=hw_power.build(old+fresh)
    # Omit degenerate R claims where there are fewer observing nights than nuisance coefficients.
    if new<25:
        power=[r for r in power if r['role']=='D'];controls=[r for r in controls if r['role']=='D']
    stats=[dict(catalog='HWO',records=sum(y['source']=='spores'for y in v),binned=len(old),jd_floor=sum(z['nights']for z in result if z['table']=='spores'),all_surveys=len(v),distinct_new_groups=new,requirements=25,eligible=int(new>=25))]
    return {'check.csv':stats,'exposure_dates.csv.gz':v,'overlap.csv':result,'nightly.csv.gz':old+fresh,'sensitivity.csv.gz':power,'controls.csv':controls}
def report():
    if OUT.exists():raise ValueError('existing outputs')
    result=run();OUT.mkdir(exist_ok=True)
    for k,a in result.items():write(OUT/k,a)
    print(result['check.csv'])
    for v in result['overlap.csv']:print(v['table'],v['inst'],v['nights'],v['clear_pre_receipt'],v['clear_post_receipt'])
if __name__=='__main__':report()
