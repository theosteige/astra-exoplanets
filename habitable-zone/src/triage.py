"""Crossmatch nearby shorter clocks, known artifacts and geometry before photometric holdouts."""
from profile_events import *
from select_stars import IDX
from scipy.spatial import cKDTree
from hybrid_design import HY
def xyz(ra,dec):
    a,b=np.radians(ra),np.radians(dec)
    return np.column_stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)])
def clocks(tics):
    assets=stars();x=assets[assets.tic.isin(tics)]
    targets=xyz(x.ra16,x.dec16)
    loc=pd.read_parquet(IDX/'coordinates.parquet',columns=['tic','ra','dec','tmag'])
    tree=cKDTree(targets)
    loc=loc[loc.ra.notna()&loc.dec.notna()].copy()
    u=xyz(loc.ra,loc.dec)
    pairs=tree.sparse_distance_matrix(cKDTree(u),np.radians(165./3600),output_type='coo_matrix')
    z=loc.iloc[pairs.col].reset_index(drop=True).copy()
    z['target']=x.tic.to_numpy()[pairs.row];z['sep']=np.round(np.degrees(pairs.data)*3600,2)
    z=z[z.sep<165]
    meta=BASE/'results'
    k=pd.read_csv(meta/'known.csv',usecols='tic pl_name status pl_orbper t0 pl_trandur'.split()).rename(columns={'pl_orbper':'period','pl_trandur':'duration','pl_name':'name'})
    k['src']='planet'
    a=pd.read_csv(meta/'external.csv').rename(columns={'source':'name','pl_orbper':'period'});a['src']='external'
    b=pd.read_parquet(IDX/'events.parquet',columns='tic period time0bt duration depth model_snr begin end'.split())
    b=b.rename(columns={'time0bt':'t0'});b['src']='TCE';b['name']=b['begin'].astype(str)+'-'+b.end.astype(str)
    s=pd.read_csv(meta/'submitted_parameters.csv',usecols='tic name per epoch dur'.split())
    s=s.rename(columns=dict(per='period',epoch='t0',dur='duration'));s['src']='ExoFOP'
    d=pd.concat([k,a,b,s],ignore_index=True)
    d['t0']=pd.to_numeric(d.t0,errors='coerce');d['period']=pd.to_numeric(d.period,errors='coerce')
    d.loc[d.t0>2.e6,'t0']-=2457000.
    d=d[(d.period>0)&np.isfinite(d.t0)]
    return z.merge(d,on='tic',how='inner')
def predictions(r,foot):
    print('forecast footprints',end=' ')
    for v in foot[foot.tic==r.tic].itertuples():
        if v.mode=='discovery':continue
        dist=delta(v.midpoint,r.P,r.T)
        ev=r.T+r.P*np.rint((v.midpoint-r.T)/r.P)
        if abs(dist)<16:
            print(f'{v.sector}{"*" if v.mode=="reserved" else "f"} {ev:.3f}({dist:.2f})',end=' ')
    print()
def summary(tics):
    tracks=clocks(tics)
    x=pd.read_csv(OUT/'ranking.csv',dtype={'reserve':str})
    h=pd.read_csv(OUT/'footprint.csv.gz')
    p=pd.read_csv(HY/'stars.csv.gz',dtype={'ffi_train':str,'ffi_test':str})
    rows=[]
    for t in tics:
        r=next(x[(x.tic==t)&(x.sign==1)].itertuples())
        data=list(unpack(t));rr=extract(data,r.P,r.T,r.D*1.12)
        m=[a for a in rr if a['series']=='pdc']
        times=np.array([a['tc']for a in m]);sec=[a['sec']for a in m]
        print('TIC',t,'P',r.P,'T',r.T,'D',r.D*24,'Rp',r.rp,'S',r.flux,flush=True)
        print('train',[(a['SECTOR'],round(a.get('CROWDSAP') or -1,3))for a,*_ in data])
        print('epochs',[(a['sec'],round(a['tc'],4),round(a['dep']),round(a['err']),round(a['cov'],2))for a in m])
        predictions(r,h)
        print('FFI',p[p.tic==t][['ffi_train','ffi_test']].values.tolist())
        pool=tracks[tracks.target==t]
        for q in pool.itertuples():
            off=abs(delta(times,q.period,q.t0))*24
            mask=off<max(1.,.75*r.D*24,.6*float(q.duration or 0.))
            num=sum(mask)
            if num>=2 or q.src!='TCE' or (q.tic==t and q.model_snr>6):
                print(q.tic,q.sep,q.src,q.name,round(q.period,7),round(q.t0,5),int(num),'/',len(off),round(np.median(off),3))
                rows.append(dict(target=t,id=q.tic,sep=q.sep,src=q.src,name=q.name,p=q.period,t0=q.t0,hits=int(num),tested=len(off),median_off_h=float(np.median(off))))
    if rows:pd.DataFrame(rows).to_csv(OUT/'crosschecks.csv',index=False)
if __name__=='__main__':summary(list(map(int,sys.argv[1:])))
