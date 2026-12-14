"""Metadata-only, direction-disjoint split. No light curves read from prospective targets."""
from geography import *
from scipy.special import ndtr,gammainc
def pick(budget=34500):
    for p in ('discovery','reserve','forecasts','roles.csv.gz','roster.csv'):
        if Path(p).exists():raise FileExistsError(p)
    meta=read('metadata/geometry.json')
    assert meta['inputs']['metadata/eligible.csv.gz']['sha256']==sha('metadata/eligible.csv.gz')
    table=pd.read_csv('metadata/eligible.csv.gz',dtype={'source_id':'int64','name_2mass':'string'})
    sec=pd.read_csv(F/'sectors.csv.gz')
    data=table[(table.gal_b.abs()>7)&(table.ruwe<1.27)&(table.ipd_frac_multi_peak<=1)&(table.tmag<=15.95)].copy()
    # Photon-noise proxies calibrated exclusively on previous stars for ranking. Each TARS
    # discovery sector is assigned an effectiveness of 0.70 (may have depth dilution).
    data['tars_ok']=(data.coordinated>1050)&(data.ours>1050)
    d=data.n.to_numpy();r=data.nlate.to_numpy();ln=(data.nlate-data.n97).to_numpy()
    zs=data.zs.to_numpy();p0=data.p_venus.to_numpy();b=data.gal_b.abs().to_numpy()
    def val(j):
        # j early late-epoch TARS visits assigned to discovery. Six or more late visits
        # can be assigned to fine-tune a sparse discovery clock without modifying reserves.
        nd=d+np.minimum(0,j);nt=np.maximum(0,j);m=nd+nt;q=r-j
        testqual=1.01
        ref=np.maximum(4.,1.25*p0)
        z1=zs*np.sqrt(np.maximum(1.,nd+.70*nt))
        z2=testqual*zs*np.sqrt(np.maximum(q,1))
        # Soft probability weights describe a heuristic ranking, not occurrence rates.
        power=0.
        for k,w in [(1.10,.44),(1.35,.36),(1.75,.20)]:
            p=np.maximum(3.25,k*p0)
            geo=.00465*data.rad.to_numpy()/(data.mass.to_numpy()*(p/365.25)**2)**(1/3)
            f=(ref/p)**(1/3)
            for rr,weight in [(1.56,.57),(2.15,.24),(2.40,.19)]:
                first=ndtr(np.log(f*z1*rr**2/7.05)/.37)*gammainc(3,20*np.maximum(m,1)/p)
                later=ndtr(np.log(f*z2*rr**2/4.9)/.37)*gammainc(2,19*np.maximum(q,1)/p)
                power+=w*weight*geo*first*later
        cost=np.maximum(1.,nd+2.1*nt)
        allowed=((nd>=2)&(q>=2)&(m>=2)&(j<=ln)&((j<=0)|data.tars_ok.to_numpy()))
        # Temper the cost penalty so complete high-information baselines rank well.
        factor=np.where(m>=4,1.04,np.where(m>=3,1.,.80))*np.where(q>=3,1.,.87)*np.where((j<=0)&(d==2)&(r>=3)&(ln>0),.75,1.)
        score=np.where(allowed,power*factor/cost**.22,0.)
        return np.array([score,z1,z2,m,q,cost])
    cand=np.arange(-5,9)
    estimates=np.stack([val(j) for j in cand])
    best=np.argmax(estimates[:,0,:],axis=0)
    vals=estimates[best,:,np.arange(len(best))]
    data['j']=cand[best]
    for k,v in zip('gain discovery_z1 test_z1 dn hn cost'.split(),vals.T):data[k]=v
    data['dn']=data.dn.astype(int);data['hn']=data.hn.astype(int)
    data['discovery_z16']=data.discovery_z1*1.6**2;data['test_z16']=data.test_z1*1.6**2
    data['discovery_z24']=data.discovery_z1*2.4**2;data['test_z24']=data.test_z1*2.4**2
    data['refper']=np.maximum(4.,data.p_venus*1.25)
    data['exp_d']=data.dn*19/data.refper;data['exp_h']=data.hn*19/data.refper
    data['rankweight']=data.gain*np.where(data.n97>0,1.09,1.)*np.where(b>16,1.,np.where(b>10,.88,.58))*np.where(data.rad<.23,1.3,1.)*np.where(data.ruwe<1.18,1.,.82)
    data=data[(data.gain>0)&(data.discovery_z24>=3.30)&(data.test_z24>=3.16)&(data.exp_d>=1.51)&(data.exp_h>=1.25)&(data.dn+data.hn>=4)].copy().sort_values('rankweight',ascending=False)
    print('Start',len(data),'potential files',data.dn.sum(),'weighted',data.cost.sum(),'ternary guard',data.tars_ok.sum())
    for v in [7,6,5,4,3.3]:
        q=data[data.discovery_z24>=v]
        print('pred z24≥',v,len(q),'median d score',round(q.discovery_z24.median(),2),'median h score',round(q.test_z24.median(),2),'cost',round(q.cost.sum()))
    # Guard other prospective targets from all simultaneous model apertures.
    a=moved(data,5)
    tree=cKDTree(a);exclude=set();chosen=[];remaining=budget
    for i,q in enumerate(data.itertuples()):
        if i in exclude or q.cost>remaining:continue
        chosen.append(i);remaining-=q.cost
        for k in tree.query_ball_point(a[i],r=1100/206264.806):
            if k<=i:continue
            limit=1070. if (q.tars_ok or data.tars_ok.iloc[k])else 335.
            if np.linalg.norm(a[i]-a[k])*206264.8<limit:exclude.add(k)
    data=data.iloc[chosen].copy()
    assert len(data)>0
    data['survey_id']=np.arange(1,len(data)+1)
    data['lane']=np.where(data.dn==2,'pair',np.where(data.dn==3,'triple','full'))
    data['tier']=np.select([(data.discovery_z16>4.)&(data.test_z16>3.),(data.discovery_z24>6.)&(data.test_z24>4.3),(data.discovery_z24>4.7)&(data.test_z24>3.8)],[1,2,3],default=4)
    data['guard']=np.where(data.tars_ok,1050.,315.)
    frame=sec[sec.source_id.isin(data.source_id)].merge(data[['source_id','survey_id','dn','tars_ok']],on='source_id',how='inner').sort_values(['survey_id','sec'])
    frame['role']=np.where(frame.groupby('source_id').cumcount()<frame.dn,'discovery','reserve')
    frame['archive']=np.where(frame.role=='discovery',np.where(frame.sec<=55,'TGLC','TARS'),'sealed')
    y=frame[(frame.role=='discovery')&(frame.sec>55)];assert (y.sec<=96).all() and y.tars_ok.all()
    # Internal and exterior controls. Insist on guard even with own proper motion.
    tree=cKDTree(moved(data,5))
    for yr in [0,5,11]:
        near=tree.query(moved(data,yr),k=2)[0][:,1]*206264.806
        assert np.all(near>data.guard.to_numpy())
    assert data.nearest.min()>315 and set(data.source_id).isdisjoint(meta['prior']+meta['neighbours'])
    for k in ['discovery','reserve']:
        sizes=frame[(frame.role==k)&(frame.sec<=110)].groupby('source_id').size().reindex(data.source_id,fill_value=0).to_numpy()
        assert np.all(sizes==(data.dn if k=='discovery'else data.hn))
    print('Selected',len(data),'discovery',int(data.dn.sum()),'TARS',len(y),'reserve ≤110',int(data.hn.sum()),'most recent',sum(data.n97>0),'budget left',remaining)
    print('Minimum separation',data[['ours','nearest','coordinated']].min().to_dict(),'min tars active',data[data.tars_ok].coordinated.min())
    print('Change split',data.j.value_counts().sort_index().to_dict(),'lanes',data.lane.value_counts().to_dict(),'tiers',data.tier.value_counts().to_dict())
    print(data[['tmag','rad','teff','dn','hn','refper','exp_d','exp_h','discovery_z16','test_z16','discovery_z24','test_z24']].quantile([0,.10,.25,.50,.75,.90,1.]).round(2).to_string())
    print('at test z=5, 1.6 / 2.25 / 2.4',*[int((data.test_z1*rr**2>=5).sum())for rr in [1.6,2.25,2.4]])
    cols='survey_id seq source_id ra dec pmra pmdec name_2mass tmag rad mass teff lum parallax ruwe ipd_frac_multi_peak gal_b ecl p_venus p_mars n nlate n97 noise zs tier lane tars_ok j dn hn refper exp_d exp_h discovery_z16 test_z16 discovery_z24 test_z24 rankweight nearest coordinated ours'.split()
    data[cols].to_csv('roster.csv',index=False,float_format='%.12g')
    frame['col']=frame.col.round(2);frame['row']=frame.row.round(2)
    frame['role_code']=np.where(frame.role=='reserve','R',np.where(frame.archive=='TGLC','D','T'))
    frame['col']=frame.col.round(2);frame['row']=frame.row.round(2)
    frame['sec']=frame.sec.astype(int)
    frame['survey_id']=frame.survey_id.astype(int)
    frame['source_id']=frame.source_id.astype('int64')
    frame['col']=frame.col.astype(float)
    frame['row']=frame.row.astype(float)
    frame['cam']=frame.cam.astype(int)
    frame['ccd']=frame.ccd.astype(int)
    frame['role_code']=frame.role_code.astype(str)
    frame=frame['survey_id source_id sec cam ccd col row role_code'.split()]
    frame.to_csv('roles.csv.gz',compression={'method':'gzip','mtime':0},index=False,float_format='%.2f')
if __name__=='__main__':pick(*map(float,sys.argv[1:]))
