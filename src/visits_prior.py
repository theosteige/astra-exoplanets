"""Identify likely repeats and harmonics including overlapping epochs of known individual events."""
from pervisit import *
from fractions import Fraction
def allpriors(ks):
    a=pd.read_csv(R/'known.csv').rename(columns={'pl_name':'label','pl_orbper':'P','pl_trandur':'dur'}).assign(list='Archive')
    b=pd.read_csv(R/'external.csv').rename(columns={'source':'label','pl_orbper':'P'}).assign(list='external')
    c=pd.read_csv('ref/ephemerides_2026-11.csv').rename(columns={'name':'label','T_ref':'t0','T14_h':'dur'}).assign(list='Tschudi')
    d=pd.read_csv(R/'submitted_parameters.csv',low_memory=False).rename(columns={'per':'P','epoch':'t0','name':'label'}).assign(list='FOP')
    e=pd.read_parquet('data/index/events.parquet',columns=['tic','period','time0bt','duration','tceid','model_snr','begin','end']).rename(columns={'time0bt':'t0','period':'P','duration':'dur','tceid':'label'}).assign(list='TCE')
    f=pd.concat([pd.read_csv('ref/eumemic'+fn+'.csv',low_memory=False)for fn in ['','_candidates_allsky','_tiers_earlier_candidates','_candidates_2026-10-08']]).rename(columns={'TIC':'tic','P_d':'P','T0_BJD':'t0','T14_h':'dur'}).assign(list='Eumemic')
    others=[]
    for n in ['clay.csv','claywatch.csv']:
        v=pd.read_csv('ref/prior_scan/'+n,low_memory=False)
        others.append(v.rename(columns={'period':'P','t14_hours':'dur'}).assign(list='Clay',label=n))
    others.append(pd.read_csv('ref/prior_scan/esl_survey_search_new.csv').rename(columns={'period_days':'P','t0_bjd_tdb':'t0','duration_h':'dur','host':'label'}).assign(list='ESL'))
    named=[]
    for t,file in [(164767175,'esl_8152.md'),(304142124,'esl_HD_95338_report.md')]:
        for ln in Path('ref/prior_scan',file).read_text().splitlines():
            if re.match(r'^\| [0-9.]+ d \|',ln):
                fs=ln.split('|')
                named.append(dict(tic=t,P=float(fs[1].strip().split()[0]),dur=float(fs[3]),label=file,list='ESL'))
    others.append(pd.DataFrame(named))
    a=pd.concat([z[z.tic.isin(ks)] for z in [a,d,b,c,f,e]+others],ignore_index=True)
    for k in ['P','t0','dur']:a[k]=pd.to_numeric(a[k],errors='coerce')
    a.loc[a.t0>2400000.,'t0']-=2457000.
    return {t:g.fillna({'label':'','dur':0.}) for t,g in a.groupby('tic')}
def assess(r,a):
    x=pd.read_csv(BASE/(r.key+'.csv')).query('case=="pdc"')
    x=x[(x['cov']>.18)&(x.z>1.2)].sort_values('ln_gain',ascending=False)
    t=x.t.values
    if not len(t)or a is None:return []
    h=r.hours
    out=[]
    for u in a.itertuples():
        if u.P<=0. or not u.P>0.:
            ratio=np.nan;drift=np.nan;rat='';err=1.
            dist=abs(t-u.t0)
        else:
            ratio=r.period/u.P
            z=min([Fraction(i,j) for i in range(1,10) for j in range(1,10) if (i==1 or j==1 or i+j<=5)],key=lambda q:abs(ratio-float(q)))
            rat=str(z)
            err=abs(ratio/float(z)-1)
            dist=abs(delta(t,u.P,u.t0))
            drift=np.min(dist)
        w=max(h,u.dur if u.dur<24 else 0.)/24.
        nearby=dist<min(max(w*.80,.038),.035*u.P if u.P>0 else np.inf)
        lax=dist<max(w*2.,.11)
        n=int(nearby.sum())
        sn=getattr(u,'model_snr',np.nan)
        group='OTHER'
        if err<.0015 or len(t)>1 and n>=2 and err<.006:group='harm'
        if n>=min(2,len(t)) and n>=.67*len(t):group='overlap'
        if (err<.0025 or n>=min(2,len(t))) and abs(ratio-1)<.005:group='prior'
        if group=='OTHER' and n>=1:group='event'
        if group=='OTHER' and (err<.006 or sum(lax)>=min(len(t),2)):group='check'
        if group!='OTHER':
            out.append(dict(key=r.key,tic=r.tic,period=r.period,sign=r.sign,group=group,src=u.list,label=u.label,p=u.P,e=u.t0,rat=rat,
                      err=err,n=n,nwing=sum(lax),total=len(t),best=nearby[0],dist1=24.*dist[0],snr=sn,begin=u.begin,end=u.end))
    return out
def analyze(tab=None):
    tab=collect()if tab is None else tab
    z=tab[(tab.pdc_lnz>9.)&(tab.step_lnz>4.)&(tab.pdc_ln1>1.5)].sort_values('overall',ascending=False).copy()
    cat=allpriors(z.tic.unique())
    match=[]
    for r in z.itertuples():match.extend(assess(r,cat.get(r.tic)))
    df=pd.DataFrame(match)
    df.to_csv(R/'visits_catalog.csv',index=False)
    status={}
    for k,d in df.groupby('key'):
        desc=[]
        for src in ['Archive','FOP','Tschudi','external','Eumemic','TCE','Clay','ESL']:
            g=d[d.src==src]
            if not len(g):desc.append('');continue
            u=min(g.itertuples(),key=lambda r:({'prior':0,'overlap':1,'harm':2,'event':3,'check':4}[r.group],-r.n,r.err))
            desc.append(u.group[0]+('+'if u.best else '−')+f'{u.n}/{u.total}'+(''if u.rat in ['','1']else '×'+u.rat))
        status[k]=dict(zip(['archive','fop','nov','ext','eum','tce','clay','esl'],desc))
    z=z.set_index('key').join(pd.DataFrame.from_dict(status,orient='index')).reset_index().rename(columns={'index':'key'}).fillna({k:''for k in ['archive','fop','nov','ext','eum','tce','clay','esl']})
    z['av']=z[['archive','fop','nov','eum','ext','clay','esl']].apply(lambda V:any(v and v[0]in 'pho'for v in V),axis=1)
    z['tce_prior']=z.tce.str[:1].isin(['p','o','h'])
    z.to_csv(R/'visits_rank.csv',index=False)
    return z
def show(x,n=25,sign=1):
    u=x[(~x.av)&(x.sign==sign)].drop_duplicates('tic').head(n)
    print(u['key period hours pdc_nev pdc_lnz pdc_ln1 step_lnz sap_lnz archive fop nov ext eum tce clay esl'.split()].round(3).to_string(index=False))
if __name__=='__main__':
    z=analyze()
    print(len(z));show(z,40)

