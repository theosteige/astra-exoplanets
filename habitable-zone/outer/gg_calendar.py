"""Exact GJ 649 timing audit. No observing values and no stored shared calibration."""
from gg_repair import *
from gp_calendar import cross
CODE2='07bb8e87f1b76b28d146f59c8ee5c818f9f5aad4a608d4d6646f2c3fde55cd9d'
OUT=U/'calendar';SPLIT=2454703.5
def readall():
    ver=verify2(CODE2);masked=validate_artifacts(CODE2,ver)
    q={};off={}
    for spec in plan()['projections']:
        tag=spec['id']
        if tag=='guard_C2':
            q[tag]=read(FIX/'valid.csv.gz');off[tag]=2400000.5
        else:q[tag],off[tag]=inspect(CODE,spec)
    return q,off,masked
def guards(q,off,masked):
    catalog=json.loads((U/'late.json').read_bytes())['other_HN'];out={}
    for i,tag in enumerate(('guard_C2','guard_D')):
        key=catalog[i]['key'];lim=catalog[i]['limits'];col=('obs_start_mjd','BJD')[i]
        out[tag]=np.array([num(r[col])+off[tag]for r in q[tag]if num(r[col])>=num(lim[r[key]])])
    if [len(v)for v in out.values()]!=[1656,1708]:raise ValueError('old holds')
    out['missing']=np.array([num(r['jd_noon'])for r in masked])
    if len(out['missing'])!=16 or len(set(x['file']for x in masked))!=8:raise ValueError('repair')
    out['others']=np.array(cross()['HN'])
    old=[r for r in read(GP/'calendar/records.csv.gz')if r['src']=='GAPS']
    for role in ('R','X'):
        out['GP_'+role]=np.array([num(r['jd'])for r in old if r['role']==role])
    if len(out['GP_X'])!=49 or len(out['GP_R'])!=45:raise ValueError('earlier GAPS')
    return out
def proximity(t,v):return float(np.min(np.abs(np.asarray(v)-t)))if len(v)else 1.e8
def optical(q):
    epoch=next(x['matches'][0]for x in json.loads((U/'provenance.json').read_bytes())['roles']if x['matches'])['split_bjd']
    if epoch!=SPLIT:raise ValueError('split')
    k=sorted([r for r in q['cls']],key=lambda r:num(r['BJD']))
    t=np.array([num(r['BJD'])for r in k]);n=sorted(set(np.floor(t)))
    if not(len(n)==68 and .5*(n[33]+n[34])==SPLIT):raise ValueError('legacy role')
    late=t[t>=SPLIT-.05]
    if len(late)!=46:raise ValueError('EP2')
    other=cross()['V'];rows=[]
    def add(src,arm,ident,t,rule):
        delta=proximity(t,late);d=proximity(t,other)if arm=='V'else None
        role='D';reason='early optical'
        if rule=='late':role='P';reason='EP2'
        elif delta<=1.02:role='X';reason='EP2 boundary'
        elif arm=='Q':role='X';reason='low count'
        elif d is not None and d<=1.02:role='X';reason='masked VIS'
        lng=dict(J=-155.48,K=-155.48,V=-2.55,Q=-70.73)[arm]
        rows.append(dict(source=src,arm=arm,key=ident,t=t,night=int(np.floor(t+lng/360.)),protected=delta,other=d if d is not None else'',role=role,reason=reason))
    for r in k:
        t=num(r['BJD']);add('cls',r['Inst'].upper(),r['recno'],t,'late'if t>=SPLIT-.05 else'early')
    for r in q['vis']:add('vis','V',r['bjd'],num(r['bjd']),'VIS')
    match=[]
    for v in q['har']:
        b,=[x for x in q['bank']if abs(num(x['BJD'])-num(v['drs_bjd']))<.00025]
        a,=[x for x in q['p3']if x['obs_publisher_did'].split('ID?')[-1]==v['adp_dpid']]
        if abs(num(a['t_min'])-num(v['mjd_obs']))>.001:raise ValueError('exposure time')
        match.append(dict(adp=v['adp_dpid'],recno=b['recno'],mjd_obs=v['mjd_obs'],eso=a['t_min'],drs=v['drs_bjd'],bank=b['BJD'],seconds=86400.*(num(b['BJD'])-num(v['drs_bjd']))))
        add('har','Q',v['adp_dpid'],num(v['drs_bjd']),'low count')
    if len(set(r['recno']for r in match))!=5:raise ValueError('bank match')
    return rows,match
def allocate():
    q,off,m=readall();ref=guards(q,off,m)
    prev,drs=optical(q);holds=[r['t']for r in prev]
    holds.extend(num(r['t_min'])+off['p3']for r in q['p3'])
    holds.extend(num(r['BJD'])for r in q['bank'])
    out=[];past=-1.e9;group=0;year=0
    for r in sorted(q['gaps'],key=lambda z:num(z['BJD'])):
        t=num(r['BJD'])+off['gaps'];d=t-past
        group+=int(d>1.02);year+=int(d>90.)
        a={k:proximity(t,v)for k,v in ref.items()}
        gap=proximity(t,holds);other=all(a[k]>(2.1 if k=='missing'else 1.02)for k in a if k!='GP_X')
        eligible=gap>1.02;screen=other and eligible
        out.append(dict(source='GAPS',key=r['recno'],target=r['Target'],t=t,night=int(np.floor(t-17.88/360.)),block=group,year=year,**a,previous=gap,clean=int(eligible),shield=int(screen),strict=int(screen and a['GP_X']>1.02)))
        past=t
    if len(set(r['night']for r in out))!=len(out):raise ValueError('paired HN')
    return prev,drs,out
def counts():
    early,drs,hn=allocate()
    print(Counter((r['arm'],r['role'])for r in early))
    print(Counter((r['arm'],r['role'])for r in { (x['arm'],x['night']):x for x in early}.values()))
    print('HARPS',max(abs(r['seconds'])for r in drs))
    forced={x['block']for x in hn if x['shield']}
    for key in ['guard_C2','guard_D','others','GP_R','GP_X','missing','previous']:
        print(key,sum(x[key]<=1.02 for x in hn),sum(x[key]<=.55 for x in hn))
    for year in sorted({x['year']for x in hn}):
        a=[x for x in hn if x['year']==year]
        print(year,len(a),a[0]['t'],a[-1]['t'],sum(x['clean']for x in a),sum(x['shield']for x in a),sum(x['strict']for x in a),sum(x['block']in forced and x['clean']for x in a))
if __name__=='__main__':counts()

