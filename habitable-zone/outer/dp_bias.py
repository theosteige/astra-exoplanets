"""Profile inter-facility alias risk. All full search volumes retained, no test selection."""
from dp_match import *
from statistics import NormalDist
def get_inputs():
    stars,cat,peaks=read_sources();ident=association(stars,cat)
    d=json.loads((DP/'internal.json').read_bytes())
    for n,v in d['outputs'].items():
        if dig(DP/n)!=v:raise ValueError('changed '+n)
    ident+=read(DP/'our_stars.csv');peaks+=read(DP/'our_peaks.csv')
    if any(not np.isfinite(num(x['period']))or num(x['period'])<=0 for x in peaks):raise ValueError('no peak')
    return ident,peaks
def classify(ident,peaks):
    m={x['link']:x for x in ident}
    by=defaultdict(list)
    for x in peaks:
        z=m[x['link']]
        if int(z['usable'])and not x['flag'].startswith('quarantine'):by[z['nearest']].append(x)
    rows=[];counts=Counter()
    for gid,vals in by.items():
        cand=[s for s in {x['arm']for x in vals}]
        if not any(not(set(a)&set(b))for a,b in combinations(cand,2)):continue
        for t,r in combinations(vals,2):
            a,b=(t,r)if t['link']<r['link']else(r,t)
            if set(a['arm'])&set(b['arm'])or {a['survey'],b['survey']}<={'prev','bank'}:continue
            p,q=float(a['period']),float(b['period'])
            aa=1/p;bb=1/q
            d=abs(math.log(p/q));counts['total']+=1
            flags={'direct':d,'harmonic':min(abs(d-math.log(n))for n in (2.,3.))}
            for k,period in [('yr',365.25636),('moon',29.53059),('sidereal',.9972696),('solar',1.)]:
                # Both signs and first/second harmonics of the periodic window, including reflected frequencies.
                flags[k]=min(abs(abs(x-n/period)-y)/y for x,y in ((aa,bb),(bb,aa))for n in (-2,-1,1,2))
            kind=min(flags,key=flags.get)
            for k,v in flags.items():
                for h in [.002,.005,.01,.02]:
                    if v<=h:counts[k+f'_{h:g}']+=1
            if flags[kind]>.02:continue
            rows.append(dict(gid=gid,a=a['link'],b=b['link'],host=m[a['link']]['name'],host2=m[b['link']]['name'],survey_a=a['survey'],survey_b=b['survey'],arm_a=a['arm'],arm_b=b['arm'],p=p,q=q,ma=a['m'],mb=b['m'],primary=kind,minimum=flags[kind],flags='|'.join(x for x in [a['known'],a['flag'],b['known'],b['flag'],a['quality'],b['quality']]if x),**flags))
    return rows,[dict(bin=k,n=counts[k])for k in sorted(counts)]
def neid_summary(ident,peaks,reg):
    lab={x['link']:int(x['alias'][1:])for x in ident if x['survey']=='neid'}
    nd=defaultdict(list)
    for x in peaks:
        if x['survey']=='neid':nd[lab[x['link']]].append(num(x['period']))
    rows=[];sky=1553.84
    targets=[x for x in peaks if x['survey']=='co'and x['arm']=='HL'and 501<num(x['period'])<550]
    if len(targets)!=2:raise ValueError('basis')
    for t in reg:
        i=int(t['cluster_id']);lo=num(t['P_hz_opt_in_d']);hi=num(t['P_hz_opt_out_d'])
        for p in nd[i]:
            r=dict(cluster=i,name=t['best_name'],pin=lo,pout=hi,n=t['ep1_n_nights'],peak=p,year_w=t['w_1yr'],wmax=t['w_max_hz'],window=t['p_max_w_hz'],band=int(400<=p<=550))
            for ref in targets:
                y=num(ref['period']);k=str(round(y));r['delta'+k]=abs(math.log(p/y));r['cycles'+k]=abs(1/p-1/y)*sky
            rows.append(r)
    if len(rows)!=100 or len(nd)!=45:raise ValueError('counts')
    return rows
def risk(rows):
    out=[]
    for p in (522,548):
        for lower,upper in [(400,550),(500,550),(p*.98,p*1.02),(p*.995,p*1.005)]:
            eligible=[v for v in rows if v['cluster']!=607 and v['pin']<=lower and v['pout']>=upper]
            n=len({v['cluster']for v in eligible})
            b=[w for w in eligible if lower<=w['peak']<=upper]
            out.append(dict(ref=p,lo=lower,hi=upper,distinct_targets=n,peak_trials=len(eligible),matches=len(b),target_matches=len(set(t['cluster']for t in b))))
    return out
def replay(reg):
    m,p=get_inputs();z,ct=pairs(m,p);ali,bins=classify(m,p);s=neid_summary(m,p,reg)
    assert sum(x['compared']for x in ct)==dict((x['bin'],x['n'])for x in bins)['total']
    ids={z['link']:z for z in m};q={z['link']:z for z in m if z['link'].startswith('P')}
    extra=[dict(gid=z['nearest'],ref=z['link'],name=z['name'],arm=z['survey'],sep=z['sep'],second=z['next'],j2000=z['sep2000'],y2016=z['sep2016'],match=z['usable'])for z in q.values()]
    print('links',len(m),len(p),'hosts',len(ct),'tested',sum(x['compared']for x in ct),'direct',len(z),'with aliases',len(ali))
    return {'associations.csv':extra,'matches.csv':z,'compared.csv':ct,'aliases.csv':ali,'trials.csv':bins,'neid_periods.csv':s,'neid_counts.csv':risk(s)}
def protocol():
    # Public static windows and counts only. Never project ep1/ep2 times, products, forecasts or control results.
    data=json.loads(Path('../rv_neid/protocol/protocol_and_split_lock.json').read_bytes())
    reg=[]
    for x in data['targets']:
        v={k:x[k]for k in ('best_name','cluster_id','P_hz_opt_in_d','P_hz_opt_out_d','ep1_n_nights')}
        v.update({k:x['ep1_window'][k]for k in ('w_1yr','w_max_hz','p_max_w_hz')})
        reg.append(v)
    return reg
if __name__=='__main__':
    import sys
    f=DP/'neid_protocol.csv'
    if '--save'in sys.argv:
        if f.exists():raise ValueError('existing')
        write(f,protocol())
    tbl=replay(read(f)if f.exists()else protocol())
    if '--save'in sys.argv:
        for file,rows in tbl.items():
            if (DP/file).exists():raise ValueError('existing')
            write(DP/file,rows)
    print([(v['ref'],v['lo'],v['target_matches'],v['distinct_targets'])for v in tbl['neid_counts.csv']])
    print([(v['bin'],v['n'])for v in tbl['trials.csv']])
    for x in tbl['aliases.csv']:
        if x['primary']=='direct'or x['minimum']>.003 or x['flags']or (x['ma']and float(x['ma'])>=10)or (x['mb']and float(x['mb'])>=10):continue
        print(x['host'],x['host2'],x['arm_a'],x['arm_b'],round(x['p'],3),round(x['q'],3),x['primary'],round(x['minimum'],5))
