"""Dates only, multiple-reduction provenance and conservative new discovery roles."""
from op_dates import *
from itertools import combinations
CODE='0bd90308c0b6f98064388a9cabcf285dfaa8a7663fc0fa3537e14bab15c68d86'
CAL=A/'audit'
def records():
    q=verify(CODE);cat={}
    for v in q:
        k=v['id'];p=OUT/(k+'.csv.gz');m=json.loads((OUT/(k+'.json')).read_bytes())
        if m['lock']!=CODE or dig(p)!=m['output']:raise ValueError('receipt')
        rows=read(p)
        if check(v,rows)!=m['offset']or len(rows)!=m['n']:raise ValueError('clock')
        cat[k]=rows
    return cat
def assemble():
    new=records();old=prior();out=[]
    def add(src,s,rec,jd,label='',role='',extra=''):
        if not 2445000.<jd<2462000.:raise ValueError('JD')
        out.append(dict(source=src,inst=s,key=str(rec),jd=jd,day=int(jd-2400000.),label=label,role=role,extra=extra))
    names={'apf':'A','lick':'L','k':'K','j':'J'}
    for v in old:add('ND',v['inst'],v['id'],num(v['jd']),v['label'],v['role'],v['guard'])
    for x in read(N/'dates/Gl411.csv.gz'):
        if x['drsobjn']!='GJ411':raise ValueError('SPIRou')
        add('IR','I',x['uri'],num(x['bjd']),x['drsobjn'],'X')
    for x in read(N/'dates/cls.csv.gz'):
        if x['CPS']=='95735':add('CLS',names[x['Inst']],x['recno'],num(x['BJD']),x['ObID'],'spent')
    if len(out)!=648+722+704:raise ValueError('prior counts')
    external={'sophie':'S','vis':'V'}
    for tag,rows in new.items():
        for x in rows:
            name=x.get('Inst','')
            k=external[tag]if tag in external else name
            add(tag,k,x['recno'],num(x['BJD'])+offset(x['BJD']),name,'published',x.get('BibCode',''))
    if len(set((z['source'],z['inst'],z['key']) for z in out))!=len(out):raise ValueError('duplicate record index')
    return out
def days(d):
    s=sorted(d)
    return int(len(s)>0)+int(np.sum(np.diff(s)>.55))
def series(v):
    g=defaultdict(list)
    for z in v:g[z['source'],z['inst'],z['role']].append(z['jd'])
    return g
def summary(rows):
    print(Counter((x['source'],x['inst'],x['role'])for x in rows));print(Counter((x['inst'],x['extra'])for x in rows if x['source']=='hwo'))
    return [dict(source=a,inst=b,role=c,n=len(v),night=days(v),mjd_min=min(v)-2400000.5,mjd_max=max(v)-2400000.5)for (a,b,c),v in series(rows).items()]
if __name__=='__main__'and sys.argv[1]=='summary':summary(assemble())
NAMES={'CARMENES':'V','SOPHIE':'S','Levy':'A','HIRES-post':'J','HIRES-pre':'K','Hamilton':'L','apf':'A','hires':'J'}
def align(rows):
    for x in rows:
        if x['source']in('hwo','hurt'):x['inst']=NAMES[x['inst']]
    return rows
def nearest(t,u):
    i=np.argmin(np.abs(t[:,None]-u),axis=1)
    return i,np.abs(t-u[i])
def pairs(rows):
    g=series(rows);info=[]
    for a,b in combinations(g.keys(),2):
        if a[1]!=b[1]:continue
        for left,right in ((a,b),(b,a)):
            d,e=g[left],g[right]
            t,u=np.asarray(d),np.asarray(e)
            ix,r=nearest(t,u)
            info.append(dict(first='-'.join(left),second='-'.join(right),count=len(d),other=len(e),unique_minute=len(set(ix[r<1./1440.])),minute=int(sum(r<1./1440.)),hour=int(sum(r<1./24.)),same_night=int(sum(r<.5)),within102=int(sum(r<=1.02)),closest=min(r),furthest=max(r),median=np.median(r)))
    return info
def gate(rows):
    held=np.array([r['jd']for r in rows if r['source']=='ND'and r['role']=='R']);ir=np.array([r['jd']for r in rows if r['source']=='IR'])
    nx=np.array([r['jd']for r in rows if r['source']=='ND'and r['role']=='X'])
    d0=np.array([r['jd']for r in rows if r['source']=='ND'and r['role']=='D'])
    assert tuple(map(len,[held,ir,nx,d0]))==(70,722,231,347)
    distance=lambda x,m:float(np.min(abs(x-m)))
    for r in rows:
        t=r['jd'];a,b,c,d=[distance(t,m)for m in (held,ir,nx,d0)]
        decision='X';reason='existing guard'
        if r['source']=='ND':
            decision=r['role'];reason='prior'
            if decision=='D'and a<=1.02:raise ValueError('D-R conflict')
        elif r['source']in('sophie','CLS'):
            if a<=1.02:reason='reserve'
            elif b<=1.02:reason='prior IR'
            elif c<=1.02:reason='prior excluded'
            elif d<=1.02:reason='prior discovery same-night'
            elif r['inst']in ('L','K'):reason='lower precision'
            else:decision='D?';reason='one source per instrument only'
        elif r['source']in ('vis','hwo'):reason='alternative reduction'
        elif r['source']=='hurt':reason='unused extension'
        r.update(delta_R=a,delta_IR=b,delta_X=c,delta_D=d,possible=decision,reason=reason)
    assert sum(x['possible']=='R'for x in rows)==70
    return rows
def report(save=False):
    a=align(assemble());t=summary(a);p=pairs(a);q=gate(a)
    g=defaultdict(list)
    for x in q:g[(x['source'],x['inst'],x['possible'],x['reason'])].append(x)
    e=[]
    for (src,inst,role,why),v in g.items():
        times=np.array([b['jd']for b in v])
        e.append(dict(source=src,inst=inst,possible=role,reason=why,n=len(v),nights=days(times),span=np.ptp(times),first=min(times),last=max(times),dist_R=min(x['delta_R']for x in v),dist_X=min(x['delta_X']for x in v),dist_IR=min(x['delta_IR']for x in v)))
    for name,data in [('summary.csv',t),('pairs.csv',p),('record.csv.gz',q),('proposed.csv',e)]:
        if save:
            f=CAL/name;CAL.mkdir(exist_ok=True)
            if f.exists():raise ValueError('existing')
            write(f,data)
    return t,p,q,e
if __name__=='__main__'and sys.argv[1]=='ledger':report(True)
