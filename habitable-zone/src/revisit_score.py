"""Score only the registered median clocks. Integrate timing draws as a check."""
from revisit_pixels import *
from cut_compare import tested,posterior
from mixed_review import spec,events,measure,mad
from scipy.special import ndtr
from concurrent.futures import ProcessPoolExecutor
N_SHIFT=2048

def inputs(name,tic):
    d=BRANCH/name
    if not (d/'photometry.json').exists():raise FileNotFoundError(name)
    for m in json.loads((d/'photometry.json').read_bytes()):
        if m['tic']!=tic or 'unusable'in m:continue
        s=m['sector'];p=d/'flux'/f'{tic}_{s}.npz'
        assert dig(p)==m['hash']
        with np.load(p)as f:
            yield dict(SECTOR=s,TICID=tic,CROWDSAP=1.,kind='pixel',sha256=m['sha256']),f['t'],f['prf'],f['small'],f['exp']*86400.

def phase_grid(s,pred,ref):
    b=pred['btjd'];p=pred['period'];d=pred['hours']/24.
    offsets=np.arange(1,N_SHIFT)*p/N_SHIFT
    for delta in offsets:
        if min(delta,p-delta)<2.5*d:continue
        e=events(s,p,b+delta,d,second=False,quad=False)
        if not len(e):continue
        r=measure(e,'p',pred['sign'])
        yield dict(delta=delta,z=r['z'],err=r['err'],n=r['n'],keep=bool(.44<=(ref['err']/r['err'])**2<=2.30 and r['n']>=.5*ref['n']))
def reduce_one(args):
    name,pred,h,tests=args
    tic=pred['tic'];root=BRANCH/name;lab=pred['tag']
    x=list(inputs(name,tic));s=spec(x)
    info=dict(tic=tic,tag=lab,sign=pred['sign'],series=len(x),tests=tests,
              clock=pred['period'],expected_ppm=pred['depth_ppm'],passes=False,covered=False)
    summ,ev=tested(s,pred)
    obs={a['beam']:a for a in summ}
    if 'p'not in obs:return info,[],[],{}
    info.update(covered=True)
    u=obs['p']
    for a in summ:info.update({a['beam']+'_'+k:v for k,v in a.items()if k!='beam'})
    if pred['draws']:
        draws=pd.read_csv(BASE/pred['draws']).to_numpy()
    else:draws=np.array([[pred[k]for k in ('btjd','period','hours','ingress')]+[pred['sign']*pred['depth_ppm']]])
    marg=posterior(x,draws,2);ap=posterior(x,draws,3)
    info['predictive']=marg['log_ratio'];info['ap_predictive']=ap['log_ratio']
    shifts=list(phase_grid(s,pred,u))
    z=np.array([q['z']for q in shifts if q['keep']])
    sig=max(1.,mad(z))if len(z)>10 else 1.e4
    zc=float(u['z']/sig);n=len(z)
    same=(1+int(sum(z>=u['z'])))/(1.+n)
    opp=(1+int(sum(-z>=u['z'])))/(1.+n)
    corrected=min(1.,max(same,opp)*tests)
    # A minimum replication screen for follow-up, never a survey FPP.
    ok=(n>=120 and zc>=4. and max(same,opp)<=.01 and corrected<.05 and
        u['log_ratio']>=4. and (marg['log_ratio'] or -1.e10)>=3. and info.get('s_z',0.)>=2.
        and (u['n']==1 or u['drop']>=1.))
    info.update(cal_z=zc,shifts=n,tail=same,opposite=opp,scale=sig,
                tail_bonferroni=corrected,passes=bool(ok))
    return info,ev,shifts,dict(primary=marg,aperture=ap)
def table(rows):
    return pd.DataFrame(rows).to_csv(index=False,float_format='%.11g').encode()
def score(name,h,workers=1):
    a,h=validate(name,h);root=BRANCH/name
    tests=1 if a['group']=='calibration'else sum(p['sign']==1 for p in a['forecasts'])
    args=[(name,p,h,tests)for p in a['forecasts']]
    res=[];evs=[];ss=[];post=[]
    def record(info,ev,shifts,mp):
        res.append(info)
        fields={k:info[k]for k in ['tic','tag']}
        evs.extend([{**fields,**e} for e in ev])
        ss.extend([{**fields,**x}for x in shifts])
        post.append({**fields,**mp})
        print(info['tic'],info['tag'],info.get('p_n',0),round(info.get('cal_z',0.),3),round(info.get('s_z',0.),3),round(info.get('predictive')or 0.,3),info['passes'],flush=True)
    if workers>1:
        with ProcessPoolExecutor(workers)as pool:
            for v in pool.map(reduce_one,args):record(*v)
    else:
        for job in args:record(*reduce_one(job))
    write_exact(root/'score.csv',table(res))
    write_exact(root/'events.csv',table(evs))
    write_exact(root/'offsets.csv.gz',gzip.compress(table(ss),mtime=0))
    write_exact(root/'predictive.json',canonical(post))
if __name__=='__main__':score(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 1)

