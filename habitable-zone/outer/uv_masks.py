"""Resolve duplicate transport receipts and mask discovery, held-out and prior nights."""
from uv_join import *
from uv_finish_dates import ADD,allow2,IDX
from uv_power import aggregate,solve,NOMINAL
ADD_HASH='9f4fafd476b91cd06519e5a46f52df9abdf20634ee5a0ffa78c34da0860c1c8a'
def uv_data(previous,bad):
    allow2(ADD_HASH)
    catalogue={x['token']:int(x['n']) for x in read(UV/'label_index.csv')}
    out=[];sources=[];records=set()
    for k in IDS:
        f=UET/(k+'.csv');label=KEYS[IDS.index(k)]
        receipts=sorted(UET.glob(k+'*.json'))
        final=[r for r in receipts if raw(r).get('rows',0)>0]
        if not final:
            if f.exists()or k not in ('u00','u03')or len(list(UET.glob(k+'_repeat*.json')))<2:raise ValueError('incomplete '+k)
            sources.append(dict(id=k,label=label,expected=catalogue[label],actual=0,receipt='',digest='',offset='',nights=0,reserved=0,prior=0,same=0))
            continue
        if len(final)!=1:raise ValueError('duplicate response')
        src=final[0];receipt=raw(src);v=read(f)
        if receipt.get('lock')!=CODE or receipt.get('sha_output')!=dig(f)or not len(v)==receipt['rows']==catalogue[label]:raise ValueError('projection')
        if k in ('u00','u03')and receipt['addendum']!=ADD_HASH:raise ValueError('transport')
        if any(int(z['offset'])!=0 or z['Star']!=label or z['id']!=k for z in v):raise ValueError('time reference')
        for z in v:
            t=jd(z['BJD']);n=int(t)
            if z['recno']in records or abs(t-num(z['nominal_jd']))>1.e-7:raise ValueError('duplicate or shifted')
            records.add(z['recno'])
            hits=[x for x in bad if x['id']==k and (int(x['night'])==n or abs(t-num(x['when']))<=.60)]
            same=[x for x in previous if x['id']==k and int(x['use'])and (int(x['night'])==n or abs(t-num(x['bjd']))<=.60)]
            reason='prior'if hits else ('date-common'if same else '')
            out.append(dict(id=k,recno=z['recno'],Star=label,bjd=t,night=n,reason=reason,reserve=int(not reason)))
        q=[r for r in out if r['id']==k]
        sources.append(dict(id=k,label=label,expected=catalogue[label],actual=len(v),receipt=str(src),digest=dig(src),offset=0,
          nights=len({x['night']for x in q}),reserved=len({x['night']for x in q if x['reserve']}),prior=sum(x['reason']=='prior'for x in q),same=sum(x['reason']=='date-common'for x in q)))
    return out,sources
def all_data():
    c,b,a,h=sweep(times());u,z=uv_data(c,b)
    return c,b,a,h,u,z
def outputs():
    c,b,a,h,u,z=all_data()
    s=[];sens=[];out=[]
    for host in chosen():
        k=host['id'];cs=[x for x in c if x['id']==k and x['use']]
        vs=[x for x in u if x['id']==k and x['reserve']]
        dates=[x['bjd']for x in cs];udates=[x['bjd']for x in vs];cuts=[x['when']for x in b if x['id']==k]
        def gap(x,y):
            g=min((abs(t-q)for t in x for q in y),default=np.inf)
            if g<.60:raise ValueError('night boundary')
            return g
        nd=aggregate(cs,k,'use');nv=aggregate(vs,k,'reserve');m=solve(host,nd,nv);s.append(m)
        out.append(dict(id=k,host=host['target_name'],legacy=len(cs),harps=sum(x['bank']=='rvbank2'for x in cs),cls=sum(x['bank']=='cls6'for x in cs),
                        uv_allowed=len(vs),uv_count=sum(x['id']==k for x in u),prior=len(cuts),d_r=gap(dates,udates),d_prior=gap(dates,cuts),r_prior=gap(udates,cuts)))
        for floor in [2.5,3.,3.5,4.5]:
            if floor==3.5:x=m
            else:x=solve(host,nd,(nv[0],nv[1],nv[2]*floor/3.5))
            sens.append(dict(uv_floor=floor,**x))
    return dict(zip(['legacy_mask.csv.gz','blocked.csv.gz','raw_matching.csv.gz','prior_dates.csv','uv_mask.csv.gz','uv_coverage.csv','power.csv','sensitivity.csv','gaps.csv'],[c,b,a,h,u,z,s,sens,out]))
def run():
    if (UV/'allocation.json').exists():raise FileExistsError
    a=outputs()
    for name,x in a.items():write(UV/name,x)
    print(len(a['legacy_mask.csv.gz']),len(a['uv_mask.csv.gz']))
    for k in IDS:
        rows=[x for x in a['sensitivity.csv']if x['id']==k];q=rows[2]
        print(k,q['nights'],q['uv_nights'],*[round(float(q[g]),3)for g in ('d3','d10','v3','v10','v10hi','phase10')],*[round(x['frac10'],3)for x in rows])
if __name__=='__main__':run()
