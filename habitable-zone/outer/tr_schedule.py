"""Review only registered clock rows, then evaluate exact phase coverage on observed nights."""
from tr_clock import *
from gx_replay import TIME_SHA
def source_times():
    calls=preflight(TIME_SHA);scope={int(t['number']):t for t in read(R/'scope.csv')if t['allowed']=='1'}
    seen=set()
    for c in calls:
        i=c['number'];a=scope[i];j=R/'timing'/('%02d.json'%i);f=j.with_suffix('.csv.gz')
        q=json.loads(j.read_bytes())
        if q['selector']!=c or q['seal']!=TIME_SHA or q.get('status')!=200 or q.get('output')!=dig(f):raise ValueError('timing receipt '+str(i))
        t=read(f)
        if len(t)!=q['n']or any(list(v)!=ALLOWED+['nominal_offset']for v in t):raise ValueError('count')
        if set(x['Number']for x in t)!={str(i)}or set(x['Name']for x in t)!={a['name']}or set(x['nominal_offset']for x in t)!={'0'}:raise ValueError('identity '+str(i))
        ix={x['recno']for x in t}
        if len(ix)!=len(t)or ix&seen:raise ValueError('row reuse')
        seen|=ix
        d=np.array([num(x['Time'])for x in t]);order=np.argsort(d,kind='stable')
        if not np.isfinite(d).all()or d.min()<2454000. or d.max()>2460000.:raise ValueError('date convention')
        yield a,d[order],np.array([int(x['recno'])for x in t])[order]
def evaluate(t,q,nper=256,nphi=4096):
    rp=1.6*.0091577;R,M=num(q['R']),num(q['M']);pin,pout=num(q['pin']),num(q['pout'])
    P=pin*(pout/pin)**((np.arange(nper)+.5)/nper)
    geo=(R+rp)/215.032/(M*(P/365.2568983)**2)**(1./3.)
    D=1.8149*R*(P/M)**(1./3.)*.80/24.
    visits=np.unique(np.floor(t));nights=[t[np.floor(t)==v]for v in visits]
    rates=[];sigs=[]
    hours=sum(np.minimum(np.diff(t),.002))*24.
    for p,h in zip(P,D):
        phcount=np.zeros((2,nphi),int)
        for v in nights:
            first=(v[0]-t[0]-h/2)*nphi/p;last=(v[-1]-t[0]+h/2)*nphi/p
            m=np.arange(int(np.floor(first)),int(np.ceil(last))+1)
            c=t[0]+(m+.5)*p/nphi
            v0,v1,v2,v3,v4,v5=np.searchsorted(v,c[None,:]+h*np.array([-1.4,-.66,-.40,.40,.66,1.40])[:,None])
            inside=v3-v2
            w=(inside>=6)&(v1-v0>=4)&(v5-v4>=4)
            phcount[0,m%nphi]+=inside>0;phcount[1,m%nphi]+=w
        rates.append([(phcount[z]>=j).mean()for z in [0,1]for j in [1,2,3]])
    rv=np.array(rates);keep={}
    for idx,k in enumerate(['hit1','hit2','hit3','full1','full2','full3']):
        keep[k]=round(rv[:,idx].mean(),9);keep['geom_'+k]=round(np.mean(rv[:,idx]*geo),10)
    return dict(number=q['number'],name=q['name'],ntimes=len(t),distinct=len(np.unique(t)),nights=len(visits),cadence_s=round(np.median(np.diff(t))*86400.,2),hours=round(hours,3),span=round(t[-1]-t[0],4),pin=pin,pout=pout,min_hr=round(min(D)*24,3),max_hr=round(max(D)*24,3),**keep)
def build(destination):
    rows=[]
    for q,t,idn in source_times():
        b=evaluate(t,q);rows.append(b);print(q['number'],b['ntimes'],b['nights'],b['hours'],b['full1'],b['full2'],flush=True)
    if len(rows)!=17:raise ValueError('incomplete timing')
    write(destination/'schedule.csv',rows)
    print({key:round(sum(z[key]for z in rows),7)for key in ('ntimes','nights','hours','geom_hit1','geom_hit2','geom_hit3','geom_full1','geom_full2','geom_full3')})
if __name__=='__main__':
    if (R/'allocation.json').exists():raise FileExistsError('sealed')
    build(R)
