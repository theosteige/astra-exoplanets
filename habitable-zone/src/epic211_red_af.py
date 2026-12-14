"""Red-star window diagnostics with disjoint calibration and audit rows."""
import epic211_red_fetch as er
from epic211_recovery import *
from epic211_windows import chunks
D=er.STORE
REP=er.HERE
def read(group,kind='EpochImage'):
    assert group in ('learn','audit')
    q=er.verify()
    g=q[q.case==group].copy()
    if group=='audit':
        z=REP/'analysis.sha256'
        for line in z.read_text().splitlines():
            h,n=line.split(maxsplit=1)
            assert sha(REP/n)==h
    files=json.loads((REP/f'{kind}_inputs.json').read_bytes())
    where=[]
    for o in files:
        for name,h in o['selected'].items():
            if name.startswith(group+'_'):
                assert set(o['sources'][group])<=set(g.index)
                p=D/kind/name
                assert sha(p)==h
                where.append(p)
    assert where
    return g,where
def load(group):
    g,fil=read(group)
    d=np.concatenate([b for f in fil for b in chunks(f,g.index.to_numpy())])
    assert set(d['sid'])<=set(g.index) and er.HOST not in d['sid']
    return g,d
def measure(group,kind='full'):
    g,d=load(group)
    arr=np.load(modelpath(kind,True))
    rho,pa=pa_grid(10)
    rows=[];scores=[]
    for j,sid in enumerate(g.index):
        u=d[d['sid']==sid]
        ny=len(np.unique(u['tid'][u['full']&(dates(u)>START)]))
        row=dict(sid=sid,ny=ny)
        if ny>=25:
            dat=setup(u,g,arr,kind=kind)
            p=primary(dat)
            a=scoremap(p,rho,pa,split(p['d']))
            av,b=a.sum(axis=0)
            values=norm(av,b);idx=values.argmax()
            rows.append(dict(row,n=len(p['d']),maxz=values[idx],r=rho[idx],pa=pa[idx],minz=values.min(),
                      zmed=np.median(values),chi=np.median(p['chi']),flux=np.median(p['f'])))
            scores.append(a)
        else:rows.append(row)
        if j%40==0:print(j,ny,flush=True)
    df=pd.DataFrame(rows).set_index('sid').join(g[['bp_rp','phot_g_mean_mag','nu_eff_used_in_astrometry','ruwe']])
    path=D/f'af_{group}_{kind}.npz'
    np.savez_compressed(path,arr=np.array(scores,dtype='f'),ids=df.index[df.ny>=25].values,rho=rho,pa=pa)
    df.to_csv(REP/f'af_{group}_{kind}.csv')
    print(df[['maxz','minz','zmed','chi']].describe().round(2),flush=True)
if __name__=='__main__':
    measure(*sys.argv[1:])
