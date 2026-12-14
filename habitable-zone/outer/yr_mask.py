"""Construct exact product and instrument masks from identity-only YR files."""
from yr_dates import *
CODE='9949ed5925165e6b2b4b1b80767df0b44956458c88209cbca5859d5c51c11e0c'
MASK=YR/'masks'
S='Wolf 359';L='LTT 3780';G='GJ 625';A='HD 147379';F='TOI-1468';B='TOI-1685';T='TOI-521'
import yr_meta_count as hc,yr_meta_public as pp
HC='cbd50acc8d600a8bc25e6299fcd2c9bda21a2335687e5ad76263536b0cce1b66'
PP='fbff3193d1b855de5ce5178f70210230baaaed25425cd8a38901934ca85d73e9'
def load():
    hc.validate(HC);pp.auth(PP)
    m=hc.fixed()['selectors'];d={}
    for q in m['public']+m['previous']:
        key=q['id'];tag=key+('_retry'if key in pp.KEYS else'');f=DAT/(tag+'.csv.gz')
        r=json.loads((DAT/(tag+'.json')).read_bytes());seal=PP if tag!=key else CODE
        if r.get('sha256')!=dig(f)or r['registration']!=seal or r['count']!=q['count']or 'problem'in r:raise ValueError('receipt '+key)
        a=read(f)
        if len(a)!=r['count']or any(list(x)!=q['fields']for x in a):raise ValueError('projection '+key)
        if tag!=key and any(r.get(k)!=v for k,v in pp.score(q,a).items()):raise ValueError('date normalization')
        d[key]=a
    return d
def jd(t):
    u=num(t)
    if 0<u<30000:u+=2450000.
    if 30000<u<72000:u+=2400000.
    if not 2430000<u<2462000:raise ValueError('BJD reference')
    return u
def oldkeys():
    sp=read('spirou/epochs/previous.csv.gz');era=defaultdict(set);days=defaultdict(set)
    for r in sp:
        era[r['key']].add('ep2'if 'ep2'in r['source'].lower()else 'old')
        if r['bjd']:
            approx=jd(r['bjd'])-2400000.5
            days[r['key']].update([int(approx-.012),int(approx+.012)])
    for i in range(6):
        for z in read('spjoint/epochs/m%02d.csv.gz'%i):
            key=sj.product(z['uri']);mjd=num(z['mjd_start'])
            if key not in era:raise ValueError('key')
            days[key].add(int(mjd));era[key].add('unstamped')
    if set(era)!=set(days)or len(era)!=9752:raise ValueError('old IR calendar '+str(len(era)))
    return days,era
def default_masks():
    masks=defaultdict(lambda:defaultdict(set));ids=defaultdict(set)
    days,era=oldkeys();ids['SP'].update(days)
    for key,nights in days.items():
        for e in era[key]:masks['SP']['R-old' if e in ('ep2','unstamped')else'D-old'].update(nights)
    for x in read('spirou/allocation.csv.gz'):
        ids['SP'].add(x['key']);masks['SP'][x['decision']+'-SP'].add(int(x['night']))
    for x in read('joint1151/potential.csv'):
        ids['SP'].add(x['key']);masks['SP']['D-JV'].add(int(x['night']))
    for x in read('joint725/ir.csv.gz'):ids['SP'].add(x['key'])
    for x in read('nirps/allocation.csv.gz'):
        k={'SPIRou':'SP','NIRPS':'NR','HARPS':'HA'}[x['instrument']]
        ids[k].add(x['uid']);masks[k][('R'if x['arm']=='S'else x['arm'])+'-NR'].add(int(x['night']))
    ids['NR'].update(x['adp']for x in read('nirps/time/prior_ids.csv.gz'))
    for proj in ['quiet','north']:
        for r in read(proj+'/parts.csv'):
            role={'discovery':'D','reserve':'R','exclude':'X'}.get(r['role'])
            if not role or role=='X':continue
            inst={'HARPS-N':'HN','HARPSN':'HN','SPIRou':'SP','IRD':'IRD','CARMENES':'VIS','CARM-VIS':'VIS'}.get(r['instrument'])
            if not inst:continue
            t=jd(r['time_jd'])-(2400000.5 if inst=='SP'else 2400000.)
            masks[inst][role+'-'+proj].update([math.floor(t-.012),math.floor(t+.012)])
    for r in read('xm/final_roles.csv.gz'):
        if r['role']in ('D','R'):
            masks[r['inst']][r['role']+'-XM'].add(int(jd(r['bjd'])-2400000.))
    return masks,ids
def save(f,a):
    f=MASK/f
    if f.is_file():
        if read(f)!=[{k:str(t)for k,t in v.items()}for v in a]:raise ValueError('replay '+str(f))
    else:write(f,a)
def closest(t,cat):
    return float(np.min(abs(np.asarray(cat)-t)))if len(cat)else np.inf
def overlaps(key,vec1,vec2):
    a=np.asarray(vec1);b=np.asarray(vec2)
    v=np.min(abs(a[:,None]-b[None,:]),axis=1)if len(b)else np.full(len(a),np.inf)
    return dict(pair=key,n1=len(a),n2=len(b),within002=int(sum(v<=.02)),within102=int(sum(v<=1.02)),distinct=int(len(set(np.argmin(abs(a[:,None]-b[None,:]),axis=1)[v<=.02])))if len(b)else 0,min_d=float(np.min(v))if len(a)else'')
if __name__=='__main__':
    masks,ids=default_masks();print({k:len(v)for k,v in ids.items()})
    print({k:{label:len(yy)for label,yy in v.items()}for k,v in masks.items()})
