"""Additional alias windows. Test both flags in both sectors.

The primary check counted only 4096 in S108 and 16384 in S109. It
therefore missed two alternate-period S109 windows at flag 4096.
"""
from lp773 import *
from sparse_follow import qlp
def past():
    a=pd.read_csv(f'results/periods/main/{T}.csv').query('sign==1')
    pred=[]
    for row in a.head(5).itertuples():
        s=109
        d,h=sap(s)
        x=d['TIME'];q=d['QUALITY']
        for k in range(int(np.ceil((np.nanmin(x)-row.t0)/row.period)),int(np.floor((np.nanmax(x)-row.t0)/row.period))+1):
            mid=row.t0+row.period*k
            idx=abs(x-mid)<.5*row.dur
            for flag in [4096,16384]:
                if sum(idx&(q==flag))<5:continue
                pred.append(dict(tic=T,tag='p'+str(int(row.rank)),p=row.period,e=row.t0,d=row.dur,ref=row.depth*1.e6,
                      s=s,k=k,mid=mid,flag=flag,n=sum(idx),good=sum(idx&(q==0)),flagged=sum(idx&(q==flag))))
    a=pd.DataFrame(pred);a.to_csv(PT/'other_clock.csv',index=False)
    rows=[]
    for r in a.itertuples(index=False):
        for order,span in [(1,.5),(2,.5),(1,.26)]:
            if r.flag==4096:rows.append(evaluate(r,'SAP_FLUX',order,span))
    b=pd.DataFrame(rows)
    b.to_csv(PT/'other_tests.csv',index=False)
    if not b.empty:print(b[[k for k in 'tag k mid flag ref count inside degree span depth lo hi delta white'.split() if k in b]].round(2).to_string(index=False))
def qlpcheck():
    for s in [108,109]:
        try:
            a=qlp(T,s);print('QLP',s,a['TIME'].shape,a.keys())
            for row in records().query('tag=="base" and s==@s').itertuples():
                k=abs(a['TIME']-row.mid)<.5*row.d
                print(row.k,np.unique(a['QUALITY'][k],return_counts=True),sum(k&np.isfinite(a['SAP_FLUX'])))
        except Exception as e:print('no',s,repr(e)[:145])
if __name__=='__main__':past();qlpcheck()

