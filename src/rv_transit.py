"""Cross-check positive and inverted transit peaks against RVs without a phase refit."""
from rv_screen import *
from vet import metrics,prior as transprior
def match(tic):
    fn=R/'periods'/'main'/f'{tic}.csv'
    vd=R/'vet'/'main'
    if not fn.is_file():return
    metrics(fn,vd,'main')
    q=pd.read_csv(vd/fn.name)
    p=q.period.values;t0=q.t0.values
    for tag,k in [('base',(1,1,False)),('act',(2,2,True)),('clean',(1,2,False))]:
        try:b=Star(tic,order=k[0],prior=k[1],activity=k[2])
        except ValueError:continue
        v=b.betas(p,t0)
        b.check(v.iloc[:2],t0)
        f=flags(v,tic)
        cols=['K','Kerr','Kz','rss1','score','freeK','angle','ks','ks_err','kc','kc_err','ll','frac1','old','side']
        q=pd.concat([q,f[cols].add_prefix(tag+'_')],axis=1)
        q[tag+'_n']=len(b.x);q[tag+'_dof']=b.dof;q[tag+'_jit']=b.jit
    if 'base_K'in q:q.to_csv(VEL/f'{tic}.csv',index=False)
def collect():
    q=pd.concat([pd.read_csv(p)for p in VEL.glob('*.csv')],ignore_index=True)
    r=cohorts();r['name']=np.where(r.hn>0,r.harps_name,r.cls_name)
    d=q.merge(r[['name','rn' if 'rn'in r else 'rvn','tmag','rad','mass','hn','cn','new']],on='tic')
    d['rp']=np.sqrt(np.maximum(0.,d.ppm)/1.e6)*109.2*d.rad
    d['mp']=d.base_K*11.18*d.mass**(2./3.)*(d.period/365.25)**(1./3.)
    d['minrv']=d[['base_Kz','act_Kz','clean_Kz']].min(axis=1)
    d['clean_ph']=d.chi.between(.03,4.)&d.red.between(.05,3.5)&(d.nsec2>=2)&(d.nomax>4.)&d.dr.between(.30,1.7)&(d.nevt>=3)&(d.bp<.70)
    d['rank_ph']=d.z*.42+d.local*.40+d.nomax*.12+d.nosec*.06-.8*np.maximum(0,d.red-1.4)-1.5*np.maximum(0,d.bp-.3)-.42*np.maximum(0,d.opp-6.8)-.7*np.maximum(0,d.floor-6.2)-1.*np.maximum(0,abs(d['diff'])-2.5).fillna(0)
    d['rank_rv']=d.minrv-.27*abs(d.base_kc/d.base_kc_err).clip(upper=6.)-.55*np.maximum(0,abs(d.base_angle)-.07)*6.
    d['rank_joint']=d.rank_ph+1.1*d.rank_rv
    d.to_parquet(ROOT/'transit_points.parquet',index=False)
    return d
def show(d,key='rank_joint',n=10):
    print(d.sort_values(key,ascending=False).drop_duplicates('tic')[['tic','name','period','z','local','opp','nevt','nsec2','chi','base_K','base_Kz','base_angle','act_Kz','rank_ph','rank_joint','rp','mp']].head(n).round(3).to_string(index=False))
def run():
    transprior()
    for tic in nightly():
        if not (VEL/f'{tic}.csv').is_file():match(tic)
    d=collect()
    print('total',d.tic.nunique())
    for sign in (1,-1):
        h=d[d.clean_ph&(d.sign==sign)&(d.old if 'old'in d else d.base_old).gt(.0004)&(d.known>.002)]
        print('sign',sign,len(h),h.tic.nunique())
        show(h,n=8)
if __name__=='__main__':run()
