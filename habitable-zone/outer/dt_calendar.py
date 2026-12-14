"""Time-only disjointness and leverage. Never load velocities or measurement headers."""
from dt_dates import *
from jr_calendar import past,exact
from nv_roster import K
import numpy as np
CODE='3f7489a4217eede716a2756cbc73f4b48ec5b95597c80670ea1f6c9ca7498c63';SPLIT=2454311.5
def projections():
    q=verify(CODE);prev=set();r={}
    for t in q:
        k=t['id'];f=OUT/(k+'.csv.gz');d=json.loads((OUT/(k+'.json')).read_bytes())
        if d['lock']!=CODE or d['n']!=t['n']or d['output']!=dig(f):raise ValueError('receipt')
        v=read(f);check(t,v);r[k]=v
        if 'url'in t:
            ids={product(x['uri'])for x in v}
            if ids&prev:raise ValueError('repeated product')
            prev.update(ids)
    return r
def gates():
    ids,old,second=past()
    sp=read('spirou/allocation.csv.gz');jd=read('joint1151/potential.csv')
    spd={int(z['night'])for z in sp if z['decision']=='D'}
    spr={int(z['night'])for z in sp if z['decision']=='R'}
    spx={int(z['night'])for z in sp if z['decision']=='X'}
    jvd={int(z['night'])for z in jd}
    sj=[r for f in sorted(Path('spjoint/epochs').glob('a??.csv.gz'))for r in read(f)]
    sjids={product(z['uri'])for z in sj};sjn={int(num(r['mjd_start']))for r in sj}
    spids={z['key']for z in sp};jvids={z['key']for z in jd}
    candid=read('novelrv/dates/cadc.csv.gz');jrids={product(z['uri'])for z in candid}
    jrheld={int(z['night'])for z in read('novelrv/schedule.csv')if z['role']=='R'}
    if len(spids)!=4787 or len(sjids)!=3822 or len(jvids)!=359 or len(jrids)!=12:raise ValueError('prior exposure keys')
    if jvids-sjids or jrheld-spr or spr&spd:raise ValueError('split')
    prior=ids|spids|sjids|jrids
    return prior,dict(ir=old,ep2=second,sp_D=spd,sp_R=spr,sp_X=spx,jv_D=jvd,sj_times=sjn,jr_R=jrheld,jr_extra={int(num(r['mjd_start']))for r in candid})
def inventory():
    v=projections();ids,masks=gates();calendar=[];summary=[];opt=[]
    for key in ['carm','cls']:
        for r in v[key]:
            w=num(r.get('bjd',r.get('BJD')))
            if w<1e5:w+=2400000.
            if not 2446000<w<2461500:raise ValueError('JD scale')
            opt.append(dict(kind=key,inst=r.get('Inst','DR1'),recno=r.get('recno',''),bjd=w,night=int(w-2400000.5),spent_only=int(key=='carm'or w<SPLIT),old_ep2=int(key=='cls'and w>=SPLIT)))
    optical=np.array([o['bjd']-2400000.5 for o in opt])
    for label in ['Gl445','TOI2120']:
        nightly=defaultdict(list)
        for p in v[label]:
            key=product(p['uri']);a,b=num(p['mjd_start']),num(p['mjd_end'])
            if key in ids:raise ValueError('already registered')
            mid=(a+b)*.5
            nightly[int(mid)].append((key,mid,int(a-.012)!=int(b+.012)))
        roster=[]
        for night,sub in sorted(nightly.items()):
            mid=np.mean([z[1]for z in sub]);nsp=len(sub)
            nominal=min(abs(t-j)for t in optical for _,j,_ in sub)if label=='Gl445'else 1e9
            flags={k:int(night in m)for k,m in masks.items()}
            clean=int(not any(q[-1]for q in sub)and nominal>1.02)
            noheld=clean*(1-int(any(flags[k]for k in ('ep2','sp_R','jr_R','jr_extra'))))
            distinct=noheld*(1-int(any(flags[k]for k in ('ir','sp_D','jv_D'))))
            full=distinct*(1-int(any(flags[k]for k in ('sp_X','sj_times'))))
            row=dict(name=label,night=night,mid=mid,n=nsp,products='|'.join(k for k,_,_ in sub),opt_gap=round(nominal,6),edge=int(any(q[-1]for q in sub)),**flags,clean=clean,noheld=noheld,distinct=distinct,full=full)
            roster.append(row);calendar.append(row)
        for flag in ('raw','clean','noheld','distinct','full'):
            sel=[r for r in roster if flag=='raw'or r[flag]];times=[z['mid']for z in sel]
            summary.append(dict(star=label,filter=flag,n=len(sel),exposures=sum(z['n']for z in sel),span=round(np.ptp(times),4)if times else 0,**{k:sum(w[k]for w in sel)for k in masks}))
    return calendar,summary,opt
def run():
    cal,summary,opt=inventory()
    for k,rows in [('calendar',cal),('coverage',summary),('old_dates',opt)]:exact(U/(k+'.csv'),rows)
    print('optical',Counter((z['kind'],z['inst'],z['old_ep2'])for z in opt))
    for q in summary:print(q['star'],q['filter'],q['n'],q['exposures'],q['span'],q['ep2'],q['sp_R'],q['sp_D'])
if __name__=='__main__':run()
