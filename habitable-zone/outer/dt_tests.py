"""Calendar-aware tests for the two discovery paths. Same paired draws on both tracks."""
from dt_model import *
from scipy.optimize import minimize_scalar
N=4095;SEED=445990
def peaks(g,track):
    a=g.a;f=g.f;v=score(g);out=[];T=np.ptp(a.t);step=f[1]-f[0]
    for j in np.argsort(v)[::-1]:
        if (j>0 and v[j]<v[j-1])or(j<len(f)-1 and v[j]<v[j+1]):continue
        if any(abs(f[j]-r['grid_f'])*T<.85 for r in out):continue
        fit=minimize_scalar(lambda h:-coef(a,1/h)['Q'],bounds=(max(f[0],f[j]-step),min(f[-1],f[j]+step)),method='bounded',options={'xatol':1.e-13})
        q=coef(a,1/fit.x);out.append(dict(track=track,rank=len(out)+1,ngrid=len(f),grid_f=f[j],grid_Q=v[j],**q))
        if len(out)==10:break
    return out
def nulls(grids,n=N):
    d=grids['DR1'];j=grids['joint'];t=j.a.t
    if not np.array_equal(t[:d.a.n],d.a.t):raise ValueError('joint rows')
    rng=np.random.default_rng(SEED);out=[]
    for label,length in [('white',0),('night',1),('week',7),('month',28)]:
        grp=np.unique(np.floor((t-ZP)/max(length,1)),return_inverse=True)[1]
        for start in range(0,n,72):
            size=min(n-start,72)
            draws=rng.normal(size=(len(t),size))if not length else rng.choice([-1.,1.],size=(max(grp)+1,size))[grp]
            maxima=[]
            for g in (d,j):
                a=g.a;v=draws[:a.n]
                z=a.M@v if not length else a.M@(v*(a.r/np.sqrt(np.maximum(.08,np.diag(a.M))))[:,None])
                maxima.append(np.max(score(g,z),axis=0))
            for i,(d0,j0)in enumerate(zip(*maxima)):out.append(dict(null=label,draw=start+i,DR1=d0,joint=j0,maximum=max(d0,j0)))
    return out
def tails(rows,q):
    ans={}
    for lab in ['white','night','week','month']:
        v=[r['maximum']for r in rows if r['null']==lab]
        ans['p_'+lab]=(1+sum(b>=q for b in v))/(1+len(v))
    return dict(**ans,p_max=max(ans.values()))
def post_select(a,pk):
    # Signed signal in the unopened instrument, only its registered cadence enters this conditional score.
    t=np.array([num(r['mid'])+2400000.5 for r in read(U/'calendar.csv')if r['name']=='Gl445'and r['noheld']=='1'])
    q=wave(t,pk['P'])@np.array([pk['cos'],pk['sin']])
    signal=design(t,False)@q
    return dict(nr=len(t),expected=np.linalg.norm(signal)/4.5,expected_high=np.linalg.norm(design(t,True)@q)/7.,phase_overlap=len(set(np.floor(((t-ZP)/pk['P']%1)*8))))
def signed_control():
    # No new product. Recompute signed transfer on the historical GJ 687 b control and eccentric GJ 436 b.
    import jv_fit
    old=jv_fit.recurring();v=read('joint1151/potential.csv')
    q={x['key']:x for x in v if x['mode']=='control'and x['star']=='Gl436'}
    b=gzip.decompress((CTRL/'headers.jsonl.gz').read_bytes())
    if sha(b)!=json.loads((CTRL/'receipt.json').read_bytes())['digest']:raise ValueError('receipt')
    pairs=[(r,q[r['key']])for r in map(json.loads,b.splitlines())if r['key']in q]
    if len(pairs)!=112:raise ValueError('missing control rows')
    w,k=jv_fit.reduce_nights(pairs,'IR','ctrl','primary')
    a=jv_fit.controls(jv_fit.packed(w))
    ok=all(r['z']>3. and r['reversed']<-3. for r in old if r['P']==38.142)
    if len(old)!=4 or len(a)!=6:raise ValueError('control')
    ok=ok and a[0]['z']>3. and a[0]['reversed']<-3.
    return dict(ctrl687=old,ctrl436=a),ok
def alias(a,pk):
    p=pk['P'];F=1/p;span=np.ptp(a.t);out=[]
    near=0
    for kind,factors in [('moon',LUN),('sid_month',27.321661),('instrument_year',YEAR),('tentative',CYCLE),('earlier_1',33.13911597979625),('earlier_2',37.579508792791465)]:
        orders=[.5,1.,2.]if kind!='instrument_year'else list(range(1,31))
        if kind=='tentative':orders=[1.,2.,3.,4.,5.]
        for h in orders:
            base=h/factors
            for y in ([-2,-1,0,1,2]if kind!='instrument_year'else[0]):
                f=abs(base+y/YEAR);df=abs(f-F)*span
                if df>1.0:continue
                win=max(abs(np.mean(np.exp(2j*np.pi*(base+q*F)*a.t)))for q in (-1,1))
                # Internal-only and high yearly harmonic matches are warnings. Lunar direct/strong window matches are serious.
                direct=int(kind in ('moon','sid_month') and df<.60 and (y==0 or win>=.35))
                near=max(near,direct)
                out.append(dict(source=kind,offset_year=y,order=h,p=1/f,dfT=df,window=win,veto=direct))
    return out,near
def compare(a,pk):
    p=pk['P'];f=1/p;w=wave(a.t,p);b=add(a,w);q0=coef(a,p);out=[]
    for lab,v in [('solar',1.),('sidereal',SID),('sid2',2*SID),('year',1/YEAR),('year2',2/YEAR),('lunar',1/LUN),('lunar2',2/LUN),('half',f),('double',f*.5)]:
        for d in (-1,1):
            if abs(f+d*v)<1.e-5:continue
            per=1/abs(f+d*v);e=wave(a.t,per);q=coef(a,per);h=add(a,e)
            cross=np.linalg.svd(np.linalg.qr(a.A@w)[0].T@np.linalg.qr(a.A@e)[0],compute_uv=False)
            out.append(dict(type=lab,sign=d,p=per,Qp=q0['Q'],Qalt=q['Q'],corr=cross.max(),other_corr=cross.min(),d_dev=a.n*np.log((h.r@h.r)/(b.r@b.r)),Qp_after=coef(h,p)['Q'],Qalt_after=coef(b,per)['Q']))
    return out
def sensors(frames,pk):
    out=[]
    for s in group(frames,'joint'):
        for name,v in s.act.items():
            b=np.isfinite(v)
            if b.sum()<10 or np.std(v[b])<1.e-12:continue
            q=cut(s,b);q.y=(v[b]-np.nanmedian(v[b]))/np.std(v[b]);q.e=np.ones(len(q.y));m=model([q])
            out.append(dict(arm=s.name,proxy=name,n=m.n,rv_r=np.corrcoef(q.y,s.y[b])[0,1],Q=coef(m,pk['P'])['Q'],**transfer(m,pk)))
    return out
def sensitivity(frames,pk):
    mode=pk['track'];arms=group(frames,mode);out=[]
    for m in ('base','line','quad','year','ecc','fast','slow','warm','cold','seasons','red7','red30','red90','low','adaptive','activity','water','chrom'):
        a=model(arms,m);u=coef(a,pk['P']);out.append(dict(mode=m,n=a.n,Q=u['Q'],amp=u['amp'],phase=u['phase'],**transfer(a,pk)))
    for m in PIPE[1:]:
        if not all((x.name,m)in frames for x in arms):continue
        a=model(group(frames,mode,m));u=coef(a,pk['P']);out.append(dict(mode=m,n=a.n,Q=u['Q'],amp=u['amp'],phase=u['phase'],**transfer(a,pk)))
    return out
def diagnose(frames,pk):
    out=[];s=group(frames,'joint');signed=lambda a:dict(n=a.n,**transfer(a,pk))
    for arm in s:out.append(dict(part=arm.name,**signed(model([arm]))))
    out.append(dict(part='HIRES',**signed(model(s[1:]))))
    dr=s[0]
    for lab,b in [('early',dr.t<np.median(dr.t)),('late',dr.t>=np.median(dr.t)),('odd',np.arange(len(dr.t))%2==1),('even',np.arange(len(dr.t))%2==0)]:
        out.append(dict(part=lab,**signed(model([cut(dr,b)]))))
    omitted=[];arms=group(frames,pk['track'])
    for i,m in enumerate(arms):
        for j in range(len(m.t)):
            q=arms.copy();q[i]=cut(m,np.arange(len(m.t))!=j)
            omitted.append(dict(arm=m.name,t=m.t[j],**signed(model(q))))
    return out,omitted
def evaluate(frames,pk,ctrl):
    a=model(group(frames,pk['track']));aliases,veto=alias(a,pk);comp=compare(a,pk)
    sensor=sensors(frames,pk);stress=sensitivity(frames,pk)
    parts,omit=diagnose(frames,pk)
    sel={r['part']:r['z']for r in parts}
    guard=max([abs(x['z'])for x in sensor]or[0.]);zmin=min(q['z']for q in stress)
    sid=min(q['d_dev']for q in comp if q['type']in ('solar','sidereal','sid2'))
    ok=[]
    if not ctrl:ok.append('controls')
    if not COMMON[0]<=pk['P']<=COMMON[1]:ok.append('edge')
    if pk['msini']>10.:ok.append('mass')
    if pk['Q']<4.:ok.append('Q')
    if pk['p_max']>.15:ok.append('trials')
    if veto:ok.append('lunar')
    if guard>3.8:ok.append('proxy')
    if min(sel['early'],sel['late'])<=0. or sel['DR1']<2.5:ok.append('split')
    if sel['HIRES']<-1.5:ok.append('opposite_HIRES')
    if min(z['z']for z in omit)<2.75:ok.append('one_night')
    if zmin<2.:ok.append('sensitivity')
    if pk['expected']<3.2 or pk['phase_overlap']<6:ok.append('power')
    if sid< -6.:ok.append('daily_prior')
    primary=int(not ok and pk['Q']>=4.7 and pk['p_max']<=.01)
    exploratory=int(not primary and not ok and pk['expected']>=3.8)
    if not primary and not exploratory and not ok:ok.append('insufficient_primary_or_transfer')
    return dict(primary=primary,exploratory=exploratory,fail='|'.join(ok),sensor_zmax=guard,min_stress_z=zmin,min_deletion=min(o['z']for o in omit),d_dev_daily=sid),dict(alias=aliases,alternatives=comp,proxies=sensor,stress=stress,parts=parts,deletions=omit)
