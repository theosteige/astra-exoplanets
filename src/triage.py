"""Prioritize additional follow-up of public two-minute threshold crossings.

Labels mean known small-planet-like signals vs other search hits in high-quality fields.
The classification score ranks follow-up and is NOT a validation probability.
"""
from sector import *
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score
R=Path('results')
def external():
    out=[]
    for tag in ['nsfp09','vet','val','val_rp8']:
        t=pd.read_csv('ref/raven_'+tag+'_table.csv.dat',low_memory=False)
        out.append(t[['ticid','bls_per','bls_t0']].rename(columns={'ticid':'tic','bls_per':'pl_orbper','bls_t0':'t0'}).assign(source='RAVEN_'+tag))
    k=pd.read_csv('ref/k2.dat',usecols=['tic_id','pl_orbper','pl_tranmid','epic_candname','disposition'])
    k['tic']=pd.to_numeric(k.tic_id.str.extract(r'(\d+)',expand=False),errors='coerce')
    k=k.dropna(subset=['tic']).copy();k['tic']=k.tic.astype('i8');k['t0']=k.pl_tranmid-2457000.
    out.append(k[['tic','pl_orbper','t0']].assign(source='K2'))
    z=pd.concat(out,ignore_index=True)
    z.to_csv(R/'external.csv',index=False)
    return z
def overlap(a,cat):
    b=a[['tic','period','time0bt','duration']].reset_index().merge(cat[['tic','pl_orbper','t0']].dropna(),on='tic')
    ratio=abs(b.period/b.pl_orbper-1)
    diff=(b.time0bt-b.t0)/b.pl_orbper
    offset=abs(diff-np.rint(diff))*b.pl_orbper
    return a.index.isin(b.loc[(ratio<.006)&(offset<np.maximum(.2,b.duration/24,)), 'index'])
def features(t):
    q=t.copy()
    q['drat']=(q.duration/24.)/(.0756*(q.sradius/10**(q.slogg-4.438)*q.period)**(1/3))
    q['mult_frac']=q.max_sngle_ev/q.max_mult_ev
    q['transratio']=q.num_transits*q.period/(q.end-q.begin+1)/27.
    q['ratio']=q.model_snr/q.max_mult_ev
    q['fitdepth']=q.depth/(q.depth_err*q.model_snr)
    q['dp']=abs(q.period-q.tcet_period)*(q.end-q.begin+1)*27./(q.period*q.duration/24)
    q['dt']=abs(q.time0bt-q.tcet_time0bt)/q.duration*24.
    q['centroid']=q.dicco_msky/q.dicco_msky_err
    q['offset']=q.ditco_msky/q.ditco_msky_err
    q['coinc']=abs(np.rint(q.period)-q.period)
    q['halfsec']=abs(np.rint(q.period/13.7)-q.period/13.7)
    q['logdu']=np.log(q.duration)
    q['local']=q.max_mult_ev/np.sqrt(q.num_transits)
    return q
def ranking():
    known=pd.read_csv(R/'known.csv')
    planets=known[known.status.isin(['Planet','CP','KP','PC'])&(known.pl_rade<8)]
    ext=external()
    a=pd.read_parquet(D/'events.parquet')
    valid=(a.period.between(.33,60.)&a.duration.between(.25,11.)&a.depth.between(20,7500)&(a.max_mult_ev<180)&(a.num_transits>=2)&(a.model_snr>5.5)&a.sradius.between(.08,2.55)&(a.slogg>3.68)&(a.prad<14))
    t=features(a[valid].copy())
    t['islabel']=overlap(t,planets)
    t['other']=t.tic.isin(known.tic)
    t['raven']=t.tic.isin(ext.tic)
    print(len(t),'labelled',t.islabel.sum(),t.other.sum(),t.raven.sum())
    # Exclude labelled stars from negative training examples.
    train=(~t.other&~t.raven)|t.islabel
    cols='period logdu sradius slog g drat steff model_snr max_mult_ev transratio ratio mult_frac depth prad impact num_transits fitdepth dp dt dicco_msky ditco_msky centroid offset bin_oedp_stat local full_conv coinc halfsec'.replace('slog g','slogg').split()
    x=t[cols].astype(float).replace([np.inf,-np.inf],np.nan)
    rng=np.random.default_rng(8668)
    folds=(t.tic//2+t.tic%37)%5
    t['like']=np.nan
    for i in range(5):
        use=train&(folds!=i)
        clf=HistGradientBoostingClassifier(learning_rate=.085,max_iter=140,max_leaf_nodes=15,max_depth=6,min_samples_leaf=40,l2_regularization=3,random_state=i)
        clf.fit(x[use],t.islabel[use])
        t.loc[folds==i,'like']=clf.predict_proba(x[folds==i])[:,1]
    test=t[train]
    print('label-ranking per-event AUC',roc_auc_score(test.islabel,test.like),'ranking only')
    t.to_parquet(D/'scored.parquet',index=False)
    rankstage(t)
def rankstage(t):
    counts=pd.read_parquet(D/'summary.parquet').rename(columns={'n':'size','secmin':'min','secmax':'max'})
    # Candidates with no ExoFOP/NASA/RAVEN/K2 object on that TIC.
    q=t[~t.other & ~t.raven].merge(counts,on='tic',how='left')
    q=q.dropna(subset=['size']).copy()
    q['base']=q['like']+.04*(q.end>=97)+.035*(q['max']>q.end+6)+.022*(q['size']>3)
    q['newtime']=(q['max']>q.end)|(q['min']<q.begin)
    q=q.sort_values('base',ascending=False)
    q.to_csv(R/'unlabelled.csv',index=False)
    a=q.drop_duplicates('tic').copy()
    a['n']=a['size'].astype(int);a['rad']=a.sradius
    a['mass']=np.clip(10**(a.slogg-4.438)*a.sradius**2,.09,2.)
    a.to_csv(R/'ranked.csv',index=False)
    print(a.like.describe(percentiles=[.75,.95,.99]))
    print(a[['tic','n','begin','end','max','period','depth','duration','prad','model_snr','max_mult_ev','like']].head(18).round(4).to_string(index=False))
    print('first 100',a.n.head(100).sum(),'independent',a.newtime.head(100).sum())
if __name__=='__main__':ranking()
