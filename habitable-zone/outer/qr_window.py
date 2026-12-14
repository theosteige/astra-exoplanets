"""Select whole observing nights by coverage and information at the date stage."""
from qr_join import *
from nv_roster import K
CAND=['GJ 3988','GJ 1151','Gl 725 A','HD 176986','TOI-5789','KOBE-1']
NAME={'GJ 3988':'q00','GJ 1151':'q01','Gl 725 A':'q05','HD 176986':'q08','TOI-5789':'q04','KOBE-1':'q03'}
def prepared():
    data=read(Q/'join.csv');out=[]
    for h in sorted(set(x['host']for x in data)):
        rows=sorted([x for x in data if x['host']==h],key=lambda x:float(x['time_jd']))
        t=np.array([num(x['time_jd'])for x in rows]);n=np.r_[0,np.cumsum(np.diff(t)>.55)]
        blocked={j for x,j in zip(rows,n)if x['id']!='q09' and x['fresh']=='0'}
        dual={j for x,j in zip(rows,n)if x['instrument']in ('CARM-VIS','CARMENES')}
        for x,j in zip(rows,n):
            if x['fresh']=='0':status=x['reason']
            elif j in blocked:status='shared blocked night'
            elif h in ('GJ 1151','GJ 3988')and j in dual and x['instrument']in ('HARPS-N','IRD'):status='same night as independent instrument'
            elif h not in CAND:status='insufficient untouched nights'
            elif h=='HD 176986'and x['instrument']!='HARPN_3.0.1':status='southern pipeline excluded'
            elif h=='KOBE-1':status='low published sensitivity'
            else:status='eligible'
            out.append(dict(**x,group=int(j),selection=status,role='exclude'))
    return out
def inputs():
    return {q['host']:q for q in read(Q/'hosts.csv')if q['host']in CAND}
def known():
    return sorted([r for r in read(Q/'defaults.csv.gz')if r['hostname']in CAND],key=lambda x:(x['hostname'],num(x['pl_orbper'])))
def sigwin(rows,ctrl,p):
    n=np.array([x['group']for x in rows],int);t=np.array([num(x['time_jd'])for x in rows])
    if len(set(x['instrument']for x in rows))!=1:raise ValueError('mixed instruments')
    dt=t-t[0];w=1./np.bincount(n)[n]
    cols=[np.ones(len(t)),dt/np.ptp(dt)]
    for x in ctrl:
        phi=2.*np.pi*dt/num(x['pl_orbper'])
        cols.extend([np.sin(phi),np.cos(phi)])
    root=np.sqrt(w[:,None]);q=np.linalg.qr(np.array(cols).T*root,mode='reduced')[0]
    phi=dt[:,None]/p
    S=np.sin(2*np.pi*phi)*root;C=np.cos(2*np.pi*phi)*root
    S-=q@(q.T@S);C-=q@(q.T@C)
    u,v,z=(np.sum(a,axis=0)for a in (S*S,C*C,S*C))
    floor=(u+v-np.sqrt((u-v)**2+4.*z*z))/sum(w)
    ph=np.sort(phi%1.,axis=0)
    gap=np.max(np.diff(np.vstack([ph,ph[0]+1.]),axis=0),axis=0)
    return dict(n=len(t),nights=len(set(n)),span=np.ptp(t),eff=floor,gap=gap)
def metric(a,ctrl,p,hold):
    flag=np.array([int(x['group'])in hold for x in a])
    tr,te=[sigwin([x for x,held in zip(a,flag)if held==part],ctrl,p)for part in (False,True)]
    valid=(tr['gap']<=.35)&(te['gap']<=.37)&(tr['eff']>=.23)&(te['eff']>=.18)&(tr['span']>=2.*p)&(te['span']>=p)
    score=valid.mean()+.1*np.median(np.minimum(tr['eff'],te['eff']))-.07*np.mean(np.maximum(tr['gap'],te['gap']))
    return tr,te,valid,score
def select(a,s,ctrl):
    h=s['host']
    if h in ('GJ 3988','GJ 1151'):
        hold={x['group']for x in a if x['instrument']in ('CARM-VIS','CARMENES')}
        if any(z['group']in hold and z['instrument']in ('HARPS-N','IRD')for z in a):raise ValueError('crossed instruments')
        return hold,1,'CARMENES holdout'
    n=np.array([x['group']for x in a]);u=np.unique(n)
    dates=np.array([num(x['time_jd'])for x in a]);epochs=np.array([np.mean(dates[n==k])for k in u])
    p=np.geomspace(num(s['pin']),num(s['pout']),241);sc=[]
    if h=='TOI-5789':
        # Two complete contiguous test blocks. Preserve independent nights in both seasons.
        k=1+np.argmax(np.diff(epochs))
        assert 50<=k<=70 and np.max(np.diff(epochs))>100.
        l,r=u[:k],u[k:];m=round(.34*len(l));j=round(.34*len(r))
        options=[set(l[b:b+m])|set(r[c:c+j])for b in range(0,len(l)-m+1,2)for c in range(0,len(r)-j+1,2)]
        mode='two complete blocks'
    else:
        options=[set(u[i:])for i in range(round(.58*len(u)),round(.72*len(u))+1)]
        mode='chronological'
    for hold in options:sc.append(metric(a,ctrl,p,hold)[3])
    return options[np.argmax(sc)],len(sc),mode
def run():
    if (Q/'allocation.json').exists():raise FileExistsError
    q=prepared();meta=inputs();cs=known();geom=[];curves=[]
    for h in CAND:
        s=meta[h];ctrl=[x for x in cs if x['hostname']==h]
        live=[x for x in q if x['host']==h and x['selection']=='eligible']
        if not live:continue
        hold,count,method=select(live,s,ctrl)
        for x in live:
            if h in CAND[:3]:x['role']='reserve'if x['group']in hold else 'discovery'
            else:x['selection']='insufficient split proxy'
        p=np.geomspace(num(s['pin']),num(s['pout']),1401)
        tr,te,valid,score=metric(live,ctrl,p,hold)
        td,tt=(np.array([num(x['time_jd'])for x in live if (x['group']in hold)==sel])for sel in (False,True))
        distance=np.min(abs(td[:,None]-tt))
        assert distance>.55 and tr['nights']>=30 and te['nights']>=15 and valid.any()
        proxy=K(3.,p,num(s['mass']))/num(s['sigma'])
        # Optimistically put the published precision on *all* table nights, including exclusions.
        n_total=len(set(x['group']for x in q if x['host']==h))
        zz=[proxy*np.sqrt(np.maximum(.0,z['eff'])*z['nights']/n_total)for z in (tr,te)]
        row=dict(host=h,method=method,options=count,nd=tr['n'],nt=te['n'],disco_nights=tr['nights'],reserve_nights=te['nights'],
            span_d=tr['span'],span_r=te['span'],min_gap=distance,geometry=valid.mean(),pmin=p[valid].min(),pmax=p[valid].max(),
            z3d_max=zz[0][valid].max(),z3r_max=zz[1][valid].max(),z10d_max=zz[0][valid].max()*10./3.,z10r_max=zz[1][valid].max()*10./3.)
        geom.append(row)
        print(h,method,count,tr['nights'],te['nights'],round(valid.mean(),2),'max K10',round(row['z10d_max'],2),round(row['z10r_max'],2),flush=True)
        for j,z in enumerate(p):curves.append(dict(host=h,p=z,valid=int(valid[j]),eff_d=tr['eff'][j],eff_r=te['eff'][j],gap_d=tr['gap'][j],gap_r=te['gap'][j],z3_d=zz[0][j],z3_r=zz[1][j]))
    assert len(geom)==5 and len(q)==2365
    write(Q/'parts.csv',q);write(Q/'geometry.csv',geom);write(Q/'phase.csv.gz',curves);write(Q/'static.csv',cs)
if __name__=='__main__':run()
