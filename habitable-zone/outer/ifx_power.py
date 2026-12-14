"""Feasibility of sparse late-M planet host FFIs, using only public sectors and prior aggregate scatter."""
from ifx_geometry import Y
from nv_base import *
import itertools
def grid():
    x=Path('ultrafaint/calibration.csv.gz');a=read(x)
    if dig(x)!=json.loads(Path('ultrafaint/allocation.json').read_bytes())['files'][str(x)]:raise ValueError('source hash')
    T=np.array([num(t['tmag'])for t in a]);sigma=np.array([num(t['hour_ppm'])for t in a])
    results=[]
    for r in read(Y/'geometry.csv'):
        if int(r['n'])<3:continue
        tm=num(r['T']);rad=num(r['R']);ids=list(map(int,r['all'].split()));month=27.31
        idx=np.argsort(abs(tm-T),kind='stable')[:48]
        sig=np.sort(sigma[idx]*np.exp(.82*(tm-T[idx])))
        lo=num(r['lo']);hi=num(r['hi'])
        p=lo*(hi/lo)**((np.arange(128)+.5)/128.)
        h=num(r['h'])*(p/lo)**(1/3)
        phases=(np.arange(116)+.5)/116.
        def count(s):
            t=(s-1)*month
            return sum(np.floor((t+y)/p[:,None]-phases)-np.floor((t+x)/p[:,None]-phases)for x,y in ((.9,12.25),(14.25,25.9)))
        seeing={s:count(s)for s in ids}
        for n_test in (1,2):
            for test in itertools.combinations(ids,n_test):
                D=[s for s in ids if s not in test]
                if len(D)<2:continue
                c=sum(seeing[s]for s in D);d=sum(seeing[s]for s in test)
                candidates=(c>=3)&(d>=1)
                factor=np.minimum(np.sqrt(.85*c*h[:,None])/8.,np.sqrt(.85*d*h[:,None])/5.)
                factor[~candidates]=0.
                row=dict(host=r['host'],tic=r['tic'],tmag=tm,radius=rad,discovery=' '.join(map(str,D)),reserve=' '.join(map(str,test)),
                  hour_q10=sig[4],hour_q50=sig[24],hour_q90=sig[43],support=candidates.mean(),two=((d>=2)&candidates).mean())
                for size in [1.6,2.,2.35,2.5]:
                    threshold=1.e6*(size/109.076/rad)**2*factor
                    label=str(round(size*10));row['threshold'+label]=np.max(threshold)
                    row['optimistic'+label]=np.mean(threshold>=sig[4])
                    row['mid'+label]=np.mean(threshold>=sig[24])
                    row['lower'+label]=np.mean(threshold>=sig[43])
                    row['empirical'+label]=np.mean(np.searchsorted(sig,threshold)/48.)
                results.append(row)
    write(Y/'power.csv',results)
    for x in sorted(set(t['host']for t in results)):
        rows=[q for q in results if q['host']==x];a=max(rows,key=lambda q:q['empirical25'])
        print(x,a['discovery'],a['reserve'],*(f'{a[k]:.5g}'for k in 'hour_q10 hour_q50 threshold25 support mid25 optimistic25 empirical16 empirical235'.split()if k in a),a['empirical24'],a['empirical25'])
if __name__=='__main__':grid()
