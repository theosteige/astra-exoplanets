"""Checks with ASAS-SN, Gaia epoch photometry, XP and RV from Sky Patrol V3.
None of these enters the planet posterior. Logs timing and available information
including negative, insensitive, and flagged observations.
"""
from hip_skypatrol import *
from hip_phot import transit
from scipy.stats import chi2, norm
from scipy.linalg import solve_triangular
# Relative to BTJD
BODIES={'b':(10.751143,1393.080052, .0242,.65,3.13),
        'c':(19.60517,1398.300838, .0244,.36,4.69),
        's':(5.839278,1387.2577, .0136,.42,3.1),
        'outer':(40.75339437134673,4275.914252778711, .027004158,.363204,5.974704)}
def phase(t,p,e):
    return t-e-np.rint((t-e)/p)*p
def shape(t,lab,shift=0,exp=90):
    p,e,k,b,h=BODIES[lab]
    dt=phase(t,p,e+p*shift)
    ok=abs(dt)<h/48.+exp/172800.
    g=np.zeros(len(t))
    # Peak depth scaling, not the ratio of squared radii
    if ok.any():
        g[ok]=transit(dt[ok],p,k,b,h/24.,.32,.265,exp/86400.,n=5)/transit(np.array([0.]),p,k,b,h/24.,.32,.265,exp/86400.,n=5)[0]
    return g
def gaia():
    r=get(query()+'/gaia','gaia')
    a=get(query()+'/gaia/photometry','epoch')
    ep=pd.DataFrame(a['columns'])
    rv=pd.DataFrame(r['rv_epochs']['columns'])
    xp=get(query()+'/gaia/xp-epochs','xp')
    assert (str(a['source_id'])==str(r['source_id'])==str(xp['source_id'])==SOURCE)
    assert a['time_scale']=='tdb' and ep.transit_id.is_unique
    assert set(ep.transit_id)==set(v['transit_id'] for v in xp['epochs'])
    assert '85357172532581876' not in set(ep.transit_id)
    out=[]
    for band in ['g','bp','rp','rv']:
        if band=='rv':
            x=rv.loc[rv.valid&np.isfinite(rv.rv+rv.bjd_tdb+rv.rv_error)]
            t=x.bjd_tdb.values-2457000.
        else:
            x=ep[(ep['q_'+band]==0)&np.isfinite(ep['bjd_tdb_'+band]+ep[band+'_mag'])]
            t=x['bjd_tdb_'+band].values-2457000.
        for lab,(p,e,k,b,d) in BODIES.items():
            dt=phase(t,p,e)*24.
            i=np.argmin(abs(dt))
            cycles=np.rint((t-e)/p).astype(int)
            out.append(dict(band=band,planet=lab,n=len(t),visits=1+(np.diff(np.sort(t))>.02).sum(),
                            t=t[i],transit=x['transit_id'].values[i],cycle=cycles[i],
                            offset_hours=dt[i],inside=(abs(dt)<d/2).sum()))
    v=pd.DataFrame(out)
    v.to_csv(DEST/'gaia_windows.csv',index=False)
    print(v.query("planet=='outer'").round(4).to_string(index=False))
    print('Gaia G clean scatter, mmag',ep.g_mag.std()*1.e3, 'unique transits',v.visits[0])
    # Formal Gaia uncertainties only, intended as a rough constraint for large stellar signals.
    rows=[]
    for period in (1,2):
        p,e,k,b,d=BODIES['outer']
        t=x.bjd_tdb.values-2457000.
        Z=np.c_[np.ones(len(t)),-np.sin(2*np.pi*(t-e)/(period*p))]
        for ph in [1,2]:
            if ph==2: Z=np.c_[Z,np.cos(2*np.pi*(t-e)/(period*p))]
            W=Z/x.rv_error.values[:,None]
            y=x.rv.values/x.rv_error.values
            c=np.linalg.inv(W.T@W);beta=c@W.T@y
            resid=y-W@beta
            q=resid@resid
            q0=((y-W[:,0]*(y@W[:,0]/(W[:,0]@W[:,0])))**2).sum()
            stats={'per':p*period,'free_phase':ph-1,'n':len(y),'medianerr':x.rv_error.median(),
                   'chi2null':q0,'pnull':chi2.sf(q0,len(y)-1),'chi2':q,'improvement':q0-q,
                   'p':chi2.sf(q0-q,ph),'offset':beta[0],'K':beta[1],'sK':np.sqrt(c[1,1]),
                   'Kcos':beta[2] if ph==2 else np.nan}
            rows.append(stats)
    r=pd.DataFrame(rows)
    r.to_csv(DEST/'gaia_rv.csv',index=False)
    print('Gaia km/s',r.round(4).to_string(index=False))

def ground():
    obs=get(query()+'/lc','lc')
    assert obs['header']['columns'][0]['name']=='bjd'
    assert 'BJD_TDB' in obs['header']['columns'][0]['desc']
    df=pd.DataFrame(obs['columns'])
    assert not df.duplicated(['camera','image_num']).any()
    records=[]; series=[]; control=[]
    for mode,bit,window in [('reference',0x617,365.25),('strict',65535,365.25),
                           ('local',0x617,30.4375),('V',0x617,365.25),('g',0x617,365.25),
                           ('unsaturated',7,365.25),('long',0x617,1e6)]:
        ok=(df.quality&bit==0)&(df.detected==1)&np.isfinite(df.mag+df.mag_err)&(df.mag_err>0)
        if mode in ['V','g']:ok&=df.band==mode
        a=df[ok].sort_values('bjd').copy()
        a['t']=a.bjd-2457000.
        a['group']=a.camera+'_'+np.floor((a.t-130.)/window).astype(int).astype(str)
        # Typical error is set by each camera, after local group centering.
        r=a.mag-a.groupby('group').mag.transform('median')
        sc=1.4826*r.abs().groupby(a.camera).transform('median')
        keep=(abs(r)<5*sc)&(a.groupby('group').mag.transform('size')>=5)&(sc>0)
        a=a[keep].copy()
        a['scatter']=sc[keep]
        a['w']=1./np.maximum(a.scatter.values,a.mag_err.values)**2
        a['w']/=a.w.mean()
        t=a.t.values
        cw=a.w.values
        group,lab=pd.factorize(a.group);group=group.astype(int)
        typ=np.bincount(group,weights=cw)
        def center(y):
            return y-(np.bincount(group,weights=cw*y)/typ)[group]
        y=center(a.mag.values)*(np.log(10.)/2.5*1.e6)
        templates={body:shape(t,body)for body in BODIES}
        X=np.column_stack([center(v) for v in templates.values()])
        nights,q=pd.factorize(np.floor(a.t+.5))
        dof=(len(q)/(len(q)-1))*((len(t)-1)/(len(t)-len(typ)-len(BODIES)))
        def measure(X,y):
            b=np.linalg.inv(X.T@(cw[:,None]*X))
            beta=b@X.T@(cw*y)
            res=cw*(y-X@beta)
            bynight=np.column_stack([np.bincount(nights,weights=res*xx) for xx in X.T])
            S=dof*b@bynight.T@bynight@b
            se=np.sqrt(S.diagonal())
            # sparse-sample leverage diagnostic, assuming a single shift per night
            W=b@(X.T*cw)
            leverage=[]
            for j,xx in enumerate(X.T):
                ell=np.bincount(nights,weights=W[j]*xx)
                leverage.append(1./(ell@ell))
            return beta,se,np.array(leverage)
        beta,se,lev=measure(X,y)
        for j,(k,h) in enumerate(templates.items()):
            cnt=h>.005
            # Uniform noise per night approximation is not used for the estimates.
            records.append(dict(mode=mode,body=k,n=len(a),nights=len(q),groups=len(typ),intransit=cnt.sum(),
                                in_nights=len(set(nights[cnt])),effn=lev[j],depth=beta[j],sigma=se[j],
                                ratio=beta[j]/se[j]))
        if mode=='reference':
            for k,h in templates.items():a[k]=h
            a['centered_ppm']=y
            a.to_csv(DEST/'asassn_data.csv',index=False)
            for shift in np.arange(1,1000)/1000.:
                H=shape(t,'outer',shift=shift)
                x2=np.column_stack((X[:,:3],center(H)))
                if (H>.1).sum()<3:continue
                bh,sh,lh=measure(x2,y)
                control.append(dict(shift=shift,n=(H>.005).sum(),nights=len(set(nights[H>.005])),depth=bh[-1],
                                    e=sh[-1],score=bh[-1]/sh[-1],lev=lh[-1]))
            for n,v in a.groupby('camera'):
                series.append(dict(camera=n,n=len(v),scatter=v.scatter.iloc[0]*1.e3,target=(v.outer>.005).sum()))
    r=pd.DataFrame(records);r.to_csv(DEST/'asassn_fits.csv',index=False)
    pd.DataFrame(series).to_csv(DEST/'asassn_cameras.csv',index=False)
    m=pd.DataFrame(control);m.to_csv(DEST/'asassn_slides.csv',index=False)
    print(r[(r['mode']=='reference')|(r.body=='outer')].round(2).to_string(index=False))
    print('Control shifts',len(m),'center and width',m[['depth','score']].quantile([.16,.5,.84]).round(2))
if __name__=='__main__':
    gaia()
    ground()

