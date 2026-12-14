"""Prior-art crosscheck of alternative published clock estimates, outside the registered primary score."""
from xg_stress import annotate
from xg_fetch import *
CODE='0008db3702d87fd44c8d9a1fca64d5b243d17c43baab729f19bbc3366f3112de'
EXTRA_RV={233193964:[('GJ 687 b 2014',38.140,.015)],124279525:[('GJ 229 A c alternative',121.995,.161)]}
def register():
    validate(CODE)
    out=Y/'supplement';out.mkdir(exist_ok=True)
    f=out/'precheck.json'
    if f.exists()or (Y/'screen').exists():raise ValueError('registration expired')
    jwrite(f,dict(utc=now(),code=CODE,sha256=dig(Path(__file__)),aliases=EXTRA_RV,
        role='Supplement to independent prior-art checks only. Prepared after retrieval began but before light-curve scoring. No relaxation of registered criteria or effect on primary results. Veto alternate published ephemeris aliases before any supplement-based handoff. Rotation range 60–62 d for GJ687 remains a red flag.'))
    print(dig(f))
def check(folder):
    obs=read(folder/'observations.csv');evt=read(folder/'events.csv.gz');fits=read(folder/'peaks.csv.gz');answers=[]
    for tic,extra in EXTRA_RV.items():
        times=[row for row in obs if int(row['tic'])==tic]
        if not times:continue
        span=max(num(x['btjd_end'])for x in times)-min(num(x['btjd_start'])for x in times)
        events=defaultdict(list)
        for t in evt:
            if int(t['tic'])!=tic:continue
            events[t['ticket']].append(dict(cycle=int(t['cycle']),pdc=num(t['pdc']),pdc_err=num(t['pdc_err'])))
        for r in fits:
            if int(r['tic'])!=tic:continue
            v=dict(sign=int(r['sign']),hours=num(r['hours']),period=num(r['period']))
            annotate(v,events[r['ticket']],(extra,61. if tic==233193964 else np.nan,[],[]),span)
            answers.append(dict(tic=tic,ticket=r['ticket'],sign=r['sign'],period=r['period'],promoted=r['promote'],extra=v['prior'],note=v['other_harmonics'],rot60to62=bool(tic==233193964 and 60<=v['period']<=62)))
    return answers
if __name__=='__main__':
    if sys.argv[1:]==['--register']:register()
    elif not sys.argv[1:]:
        v=check(Y/'screen');out=Y/'supplement'/'aliases.csv'
        if out.exists():raise FileExistsError(out)
        if v:write(out,v)
        print(len(v),'templates checked',sum(bool(t['extra'])for t in v),'matches',sum(bool(t['extra'])and t['promoted']=='True'for t in v),'promotions affected')
    else:raise SystemExit('Use no arguments after scoring.')
