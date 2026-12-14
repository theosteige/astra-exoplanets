"""One-visit signed instrument diagnostic for EPIC 211904757."""
import epic211_lco_flux as lf
import epic211_lco_diff as ld
import epic211_lco_images as im
from epic211_lco_plan import *
from scipy.stats import t as student
from scipy.ndimage import gaussian_filter
from importlib import metadata
RESULT=D/'result'
TEST=D/'test_lock.json'
AUDIT=D/'control_lock.json'
FIRST=im.FIRST
SCI=int(GID);NIGHT=3322
MAIN=('16','Pc','adj')
MODELS=[MAIN,('16','P','adj'),('16','PC','adj'),('16','I','adj'),('16','PQC','adj'),('g','Pc','adj'),
        ('18','Pc','adj'),('20','Pc','adj'),('14','Pc','adj'),('22','Pc','adj'),('16','Pc','time'),('16','Pc','global')]
def csv(p,d):
    put(p,d.to_csv(index=False,float_format='%.12g').encode())
def save(p,d):
    put(p,(json.dumps(d,indent=2,allow_nan=False,sort_keys=True,default=lambda v:v.item())+'\n').encode())
def checkfiles(path,proof):
    assert __debug__ and proof and sha(path)==proof
    z=json.loads(path.read_bytes())
    assert z['assignment']==sha(SPLIT)==FIRST
    verify()
    for p,h in z['inputs'].items():assert sha(TOP/p)==h,p
    return z
def trainfiles():
    return [D/f'retrieval_train/{n}.json' for n in verify()[0].query('role=="train"').id]
def seal():
    assert not AUDIT.exists() and not TEST.exists() and not (D/'retrieval_closed').exists()
    q=ld.load()
    assert len(pd.read_csv(EXT/'train_screen.csv'))==189
    assert set(q.role)=={'fit','science'} and set(q.id)==set(verify()[0].query("role=='train'").id)
    h,_,r=ld.learn(q,'16')
    assert len(h)==32 and h.eligible.sum()==24 and len(r)==63
    csv(D/'training_visits.csv',h.reset_index())
    put(D/'search.csv',(EXT/'train_screen.csv').read_bytes())
    files=[SPLIT,*trainfiles(),lf.STAT,D/'search.csv',D/'training_visits.csv',D/'MEASUREMENT.md',D/'pilot.json',
        *[TOP/'src'/f'epic211_lco_{x}.py'for x in ('plan','images','flux','diff','test')]]
    save(AUDIT,dict(utc=now(),assignment=FIRST,training=32,nref=len(r),unopened=sorted(HOLD),primary=MAIN,
        inputs={str(p.relative_to(TOP)):sha(p)for p in files},software={k:metadata.version(k)for k in ['pandas','numpy','astropy','scipy']}))
    print(sha(AUDIT))
def train(replay=False):
    # Always reduce all the off-event stamps from their checked original arrays.
    o=lf.run(which=('fit','science','audit'))
    o=o.sort_values(['id','sid']).reset_index(drop=True)
    return o
def continuous(data,cal,ap,model,mode):
    v=ld.detrend(data,cal,ap,model,leave=False)
    if v.empty:return pd.DataFrame(),pd.DataFrame()
    n=ld.nights(v)
    # Reduce a frame-dependent calibration contribution as fully shared within a visit.
    q=ld.contrast(n,mode)
    if q.empty:return q,n
    q['scale0']=np.sqrt(q.noise**2+q.lever**2*(2600.**2+q.calerr**2))
    q['z0']=q.depth/q.scale0
    return q,n
def nulls(q):
    g=q[(q.role=='audit')&(q.mag.between(12.7,16.3))&(q.sep>13)&(q.photon<6700)].copy()
    return g
def scored(q,inflate):
    q=q.copy()
    q['scale']=q.scale0*inflate
    q['z']=q.depth/q.scale
    q['ppm']=-1.e6*np.expm1(-q.depth/1.e6)
    for c in (95,99):
        q['upper'+str(c)]=-1.e6*np.expm1(-(q.depth+student.ppf(c/100,5)*q.scale)/1.e6)
    return q
def controls(x):
    tables=[];rows=[]
    for ap,m,mode in MODELS:
        meta=dict(aperture=ap,model=m,baseline=mode)
        cal=ld.learn(x,ap)
        q,n=continuous(x,cal,ap,m,mode)
        g=nulls(q);assert g.sid.nunique()>=4
        z=g.z0
        k=max(1.,float(np.quantile(abs(z),.6827)),float(np.quantile(abs(z),.90)/1.645))
        lab=scored(g,k)
        ss=scored(q[q.role=='science'],k)
        tables.append(pd.concat([lab,ss]).assign(**meta))
        f=dict(**meta,n=len(g),nstar=g.sid.nunique(),nnight=g.night.nunique(),inflate=k,
               median_z=float(lab.z.median()),rms_z=float(np.sqrt(np.mean(lab.z**2))),
               scale_ppm=float(lab.scale.median()),dip3=int((lab.z>=3).sum()),rise3=int((lab.z<=-3).sum()),
               target_off_max=float(abs(ss.z).max()),target_scale=float(ss.scale.median()))
        f['usable']=bool(f['nstar']>=8 and f['n']>=24 and f['nnight']>=3 and abs(f['median_z'])<=.5 and f['rms_z']<=2. and f['target_off_max']<3. and f['dip3']+f['rise3']<=.08*len(g))
        rows.append(f)
    return pd.DataFrame(rows),pd.concat(tables,ignore_index=True)
DEPTHS=(-20000,-10000,-5000,-2000,-1000,0,1000,2000,5000,10000,20000)
def illum(id):
    st,v,h=lf.stamp(id,'train')
    masks=lf.fitmask(st,pd.read_csv(lf.STAT))
    sel=(st.source_id==SCI)|((st.role=='audit')&st.phot_g_mean_mag.between(12.7,16.3)&(st.sep>13))
    for j in np.flatnonzero(sel):
        w=st.iloc[j];raw=v['data'][j].astype(float)
        bad=(v['bpm'][j]!=0)|~np.isfinite(raw)|(raw>.8*h['SATURATE'])
        outer=(lf.RD>=25)&(lf.RD<35)&~bad
        for dx,dy,r in masks[j]:outer&=((lf.X-dx)**2+(lf.Y-dy)**2>r**2)
        bg,q,s,n=lf.sky(raw,outer)
        if n<=450:continue
        q=np.nan_to_num(q)
        xy=np.array([w.x,w.y])
        u,vv=lf.cent(q,xy)
        rr=np.hypot(lf.X-u,lf.Y-vv)
        prof=np.maximum(gaussian_filter(q,1.1),0)*np.clip(22.-rr,0.,1.)
        weight=np.clip(16.5-rr,0.,1.)
        norm=np.sum(weight*q)
        if norm<=0 or np.any((weight>0)&bad):continue
        prof*=norm/np.sum(weight*prof)
        for depth in DEPTHS:
            _,z,_,_=lf.sky(raw-prof*depth/1.e6,outer)
            z=np.nan_to_num(z)
            du,dv=lf.cent(z,xy)
            m=np.sum(np.clip(16.5-np.hypot(lf.X-du,lf.Y-dv),0,1)*z)
            yield dict(id=id,sid=int(w.source_id),injected=depth,measured=1.e6*(1.-m/norm))
def primary(df):
    return df[(df.aperture.astype(str)==MAIN[0])&(df.model==MAIN[1])&(df.baseline==MAIN[2])]
def audit(proof,replay=False):
    checkfiles(AUDIT,proof)
    x=train(replay=replay)
    s,q=controls(x)
    if not replay:
        csv(D/'controls.csv',s);csv(D/'control_nulls.csv',q)
    else:
        check_frame(D/'controls.csv',s);check_frame(D/'control_nulls.csv',q)
    print(s.iloc[0].to_dict(),flush=True)
    trainids=pd.read_csv(D/'training_visits.csv').query("eligible").id
    inj=pd.DataFrame([z for i in trainids for z in illum(i)])
    assert set(inj.injected)==set(DEPTHS)
    gain=inj[inj.injected!=0].eval('measured/injected')
    print('pixel_gain',len(inj),np.percentile(gain,[0,1,50,99,100]))
    chosen=primary(q)
    rows=[]
    for depth in DEPTHS:
        for role,z in chosen.groupby('role'):
            diff=-1e6*np.log1p(-depth/1e6)
            score=(z.depth+diff)/z.scale
            rows.append(dict(ppm=depth,role=role,n=len(z),zmed=score.median(),dip3=float((score>=3).mean()),rise3=float((score<=-3).mean())))
    power=pd.DataFrame(rows)
    if not replay:
        csv(D/'control_pixels.csv',inj);csv(D/'control_power.csv',power)
    else:
        check_frame(D/'control_pixels.csv',inj);check_frame(D/'control_power.csv',power)
    return x
def issue(proof):
    checkfiles(AUDIT,proof)
    assert not TEST.exists() and not (D/'retrieval_closed').exists()
    f=[AUDIT,*[D/k for k in ('controls.csv','control_nulls.csv','control_pixels.csv','control_power.csv','COVERAGE.md')]]
    meta=dict(utc=now(),assignment=FIRST,test=sorted(HOLD),control_lock=proof,primary=MAIN,variants=MODELS,
        inputs={**json.loads(AUDIT.read_bytes())['inputs'],**{str(p.relative_to(TOP)):sha(p)for p in f}})
    save(TEST,meta);print(sha(TEST))
def check_frame(path,new):
    old=pd.read_csv(path,float_precision='round_trip')
    news=pd.read_csv(__import__('io').StringIO(new.to_csv(index=False)),float_precision='round_trip')
    pd.testing.assert_frame_equal(old,news,rtol=1e-9,atol=1e-5,check_dtype=False)
def measurement(proof,off=None,replay=False):
    prereg=checkfiles(TEST,proof)
    assert prereg['test']==sorted(HOLD)
    if off is None:off=train()
    assert set(off.id)==set(verify()[0].query("role=='train'").id)and off.role.nunique()==3
    on=lf.run('closed',proof,which=('science','fit','audit'))
    assert set(on.id)==HOLD and set(ld.daynum(on.bkjd))=={NIGHT}
    all=pd.concat([off,on],ignore_index=True).sort_values(['id','sid']).reset_index(drop=True)
    s=pd.read_csv(D/'controls.csv',dtype={'aperture':str})
    old=pd.read_csv(D/'control_nulls.csv',dtype={'aperture':str})
    rows=[];tabs=[]
    base=ld.learn(off,'16')[1]
    info=ld.framecut(on,base)[0].reset_index()
    for j,(ap,m,mode) in enumerate(MODELS):
        sig=s.iloc[j]
        assert (sig.aperture,sig.model,sig.baseline)==(ap,m,mode)
        cal=ld.learn(off,ap)
        q,z=continuous(all,cal,ap,m,mode)
        if q.empty:
            rows.append(dict(aperture=ap,model=m,baseline=mode,controls=0,usable=False))
            continue
        current=scored(q[q.night==NIGHT],sig.inflate)
        g=nulls(current)
        sub=current[current.role=='science']
        tabs.append(pd.concat([g,sub]).assign(aperture=ap,model=m,baseline=mode))
        prior=old[(old.aperture==ap)&(old.model==m)&(old.baseline==mode)&(old.role=='audit')]
        f=dict(aperture=ap,model=m,baseline=mode,controls=len(g),control_max=float(g.z.abs().max()),control_median=float(g.z.median()),
            usable=False)
        if not sub.empty:
            t=sub.iloc[0]
            for k in ['depth','ppm','scale','noise','z','upper95','upper99','N','calerr','nfit','gap','sp','formal','scatter']:f[k]=t[k]
            f.update(p_dim=(1+sum(prior.z>=t.z))/(1+len(prior)),p_bright=(1+sum(prior.z<=t.z))/(1+len(prior)),
              event_dim=(1+sum(g.z>=t.z))/(1+len(g)),event_bright=(1+sum(g.z<=t.z))/(1+len(g)))
            f['usable']=bool(sig.usable and t.N>=3 and len(g)>=8 and abs(g.z.median())<=.6 and
                (abs(g.z)>3).mean()<=.10 and t.sp<=2.5 and (mode!='adj' or t.gap<=1.5))
        rows.append(f)
    scored_all=pd.DataFrame(rows)
    actual=pd.concat(tabs,ignore_index=True) if tabs else pd.DataFrame(columns=['sid','night','depth'])
    f=rows[0]
    accept=False
    if f['usable']:
        accept=(f['event_dim']<=.10 and f['z']>=3 and f['p_dim']<.01 and abs(f['ppm']-1000.)<2*f['scale'] and
            sum(scored_all.usable)>=4 and (scored_all[scored_all.usable].z>0).all())
    status=dict(assignment=FIRST,test=proof,independent_visits=1,n_train=len(set(off.id)),n_test=len(set(on.id)),
          after_quality=int(info.eligible.sum()),primary_eligible=f['usable'],recovery=bool(accept),
          observed="insufficient precision or controls" if not accept else "review SNR, controls and calibration manually")
    for name,z in [('frames',info),('all',actual),('case',scored_all),('source',on[on.role=='science'])]:
        file=RESULT/(name+'.csv')
        if replay:check_frame(file,z)
        else:csv(file,z)
    if replay:assert json.loads((RESULT/'status.json').read_bytes())==status
    else:save(RESULT/'status.json',status)
    print(status,rows[0])
if __name__=='__main__':
    assert __debug__
    op=sys.argv[1]
    if op=='control_lock':seal()
    elif op=='audit':audit(sys.argv[2])
    elif op=='issue':issue(sys.argv[2])
    elif op=='score':measurement(sys.argv[2])
    elif op=='replay':
        proof=sys.argv[2]
        x=audit(checkfiles(TEST,proof)['control_lock'],True)
        measurement(proof,x,replay=True)
        print('Offline reproduction passed')
    else:raise ValueError(op)
