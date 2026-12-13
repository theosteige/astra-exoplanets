"""Post hoc survey-wide sign and recurrence diagnostics."""
from wide_rank import *
from tic425_phot import T,HOME
from pervisit import score
from pathlib import Path
NOUT=HOME/'survey';NOUT.mkdir(exist_ok=True)
def screen():
    rows=[];eligible=[]
    for p in sorted(WD.glob('*.npz')):
        t=int(p.stem)
        with np.load(p)as a:
            h=a['H'];ns=int(a['nsec']);tau=float(a['tau'])
        if ns<4 and t!=T:continue
        eligible.append((t,ns,len(h)))
        if not len(h):continue
        hr=h[:,18];rr=hr/(24.*tau*np.cbrt(h[:,3]/BINS))
        use=(h[:,10]>=4)&(h[:,9]>=6)&(rr>.34)&(rr<1.7)&(h[:,5]>4)&(h[:,13]>-4)&(h[:,6]<9)&(h[:,15]>=2)&(h[:,11]>=1)&(h[:,12]<=1.25*h[:,4])&(h[:,7]>=6.15)
        for sig in [1,-1]:
            for method,ix in [('nominal',use),('fraction',use&(h[:,9]*3>=h[:,8]*2))]:
                m=h[ix&(h[:,17]==sig)]
                if not len(m):continue
                v=m[m[:,7].argmax()]
                rows.append([t,method,ns]+v.tolist())
    names='ia ib k pp z drop chi rank n n3 nsec3 clear peak weak depth n4 n5 sign duration nmin seeds'.split()
    x=pd.DataFrame(rows,columns=['tic','rule','nsec']+names)
    x['period']=x.pp/BINS;x['epoch']=x.ia/BINS;x['sign']=x['sign'].astype(int)
    x=x.merge(pd.read_csv(R/'search_cohorts.csv')[['tic','batch','rad','mass','tmag']],how='left',on='tic',validate='m:1')
    x['key']=[f'{t}_{s}_{i:.8f}_{j:.5f}_{h}'for t,s,i,j,h in zip(x.tic,x.sign,x.period,x.epoch,x.duration)]
    g=pd.read_csv(R/'known.csv').dropna(subset=['pl_orbper'])
    def match(t,p):
        z=g[g.tic==t]
        if not len(z):return np.nan
        v=z.pl_orbper.to_numpy()
        r=np.maximum(p/v,v/p)
        m=np.abs(np.rint(r)/r-1.)<.002
        return ' | '.join(z.pl_name[m].dropna().unique().tolist())
    x['known_clock']=[match(t,p)for t,p in zip(x.tic,x.period)]
    x.to_csv(NOUT/'recurring.csv',index=False)
    pd.DataFrame(eligible,columns=['tic','nsec','peaks']).to_csv(NOUT/'parent.csv',index=False)
    print('parents',len(eligible),'total',sum(1 for _ in WD.glob('*.npz')))
    print(x.groupby(['rule','sign'])['rank'].agg(['count','median','max',lambda v:sum(v>=8.5),lambda v:sum(v>=9.51775)]).round(3))
    print(x[x.tic==T][['rule','rank','period','n','n3','sign']].round(5))
def load():
    d=pd.read_csv(NOUT/'recurring.csv')
    local=pd.read_parquet(RR/'B.parquet')
    z=local[(local.tic==T)&(local['rank']>=9.51775)].copy()
    z=z[~((z['sign']==1)&(abs(z.period-14.245071684587813)<1.e-7))].copy() # the same row is in the two recurring lists
    z['rule']='local'
    return pd.concat([d[d['rank']>=8.5],z],ignore_index=True)
def run_all():
    z=load()
    a=z.drop_duplicates(['tic','sign','period','epoch','duration']).copy()
    a['period']=a.pp.fillna(a.period*BINS)/BINS;a['epoch']=a.ia.fillna(a.epoch*BINS)/BINS
    by={}
    for r in getobs(a.tic):by.setdefault(r[0],[]).append(r)
    def one(group):
        t,d=group;f=NOUT/f'v_{t}.csv'
        if f.exists():return
        try:
            v,meta=input_data(next(d.itertuples()),by[t])
            events=[];rows=[]
            for r in d.itertuples():
                val=dict(key=r.key,tic=t,phase=r.epoch,per=r.period,hashes=json.dumps(meta))
                for tag,k,gap in [('pdc','PDCSAP_FLUX',False),('step','PDCSAP_FLUX',True),('sap','SAP_FLUX',False)]:
                    info,u=score(r,k,gap,series=v)
                    if info:
                        val.update({tag+'_'+k:float(val)for k,val in info.items()})
                        events.append(u.assign(key=r.key,case=tag))
                rows.append(val)
            if events:pd.concat(events,ignore_index=True).to_csv(NOUT/f'e_{t}.csv',index=False)
            pd.DataFrame(rows).to_csv(f,index=False)
            print('ok',t,len(d),flush=True)
        except Exception as err:print('error',t,type(err).__name__,str(err)[:95],flush=True)
    print('originals',len(z),len(a),len(by),flush=True)
    with ThreadPoolExecutor(2)as ex:list(ex.map(one,a.groupby('tic',sort=False)))
def report():
    a=load()
    x=pd.concat([pd.read_csv(f)for f in NOUT.glob('v_*.csv')],ignore_index=True)
    d=a.merge(x,on=['tic','key'],how='left',validate='m:1')
    d['native']=np.minimum(d.pdc_lnz,d.step_lnz)+.6*d.pdc_ln1+.2*d.sap_lnz
    d['clean']=d.pdc_ln1.gt(5.5)&d.sap_ln1.gt(4)&d.step_ln1.gt(3)
    d.to_csv(NOUT/'native.csv',index=False)
    m=d[(d.tic==T)&(d['sign']==1)&(d.rule=='nominal')].iloc[0]
    print('base',m['rank'],m.native,m.pdc_ln1,m.sap_ln1,m.step_ln1)
    print('unassessed',d[d.hashes.isna()].tic.unique())
    out=[]
    for (k,s),u in d[d.rule!='local'].groupby(['rule','sign']):
        for label,cut in [('measure',8.5),('atLeast',9.51775)]:
            v=u[u['rank']>=cut]
            out.append(dict(rule=k,sign=s,cut=label,n=len(v),clean=sum(v.clean),native=sum(v.native>=m.native-1e-8),both=sum((v.native>=m.native-1e-8)&v.clean),
                 consistent=sum((v.pdc_ln1>=m.pdc_ln1-1e-8)&(v.sap_ln1>=m.sap_ln1-1e-8)&(v.step_ln1>=m.step_ln1-1e-8))))
    w=pd.DataFrame(out);w.to_csv(NOUT/'stats.csv',index=False)
    print(w.to_string(index=False))
    print(d[d.tic==T][['rule','sign','period','rank','n3','pdc_ln1','sap_ln1','step_ln1','native']].round(2).to_string(index=False))
if __name__=='__main__':
    for tag in sys.argv[1:]:dict(screen=screen,run=run_all,report=report)[tag]()
