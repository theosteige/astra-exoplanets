"""Reduce only the five-target historical allocation. Error floors are in m/s."""
from co_extract import *
from types import SimpleNamespace
ALLOC='a78efde2f7d7b8dd7f7021a506281c1ceb2e6185edfd1f791e14d3e69ae3fd11'
PROXY=['dLW','Halpha','CRX','BIS','FWHMDRS','Contrast','NaD1','NaD2','RHKp','BERV','SVal']
REF=2456500.
def medscatter(y):
    return 1.4826*np.median(abs(y-np.median(y)))
def pack(rows,id,pipe='primary'):
    cur=[x for x in rows if x['id']==id];cls=bool(cur and 'Inst'in cur[0])
    assert cur
    key=('RVel'if cls else 'RVdrsnzp'if pipe=='DRS'else 'DRVmlc'if pipe=='native'else 'DRVmlcnzp')
    get=lambda k:np.array([num(x.get(k))for x in cur],float)
    t=np.array([tdb(x['BJD'])for x in cur]);y=get(key);dy=get('e_'+key);snr=get('SNRDRS')
    ok=np.isfinite(t+y+dy)&(dy>0)&(dy<=10.)
    if not cls:
        if pipe!='lenient':ok&=get('Flag')==0
        ok&=~np.isfinite(snr)|(snr>=(10. if pipe=='lenient'else 20.))
    grp=np.array([x['Inst'] for x in cur])if cls else np.where(t<FIBRE,'hp','hn')
    a=np.array([get(k)for k in PROXY]).T;out=[];info=[]
    # Group offsets and extreme spectra before binning. Use a broad cut to retain known orbital motion.
    for g in sorted(set(grp)):
        m=ok&(grp==g)
        if not m.any():continue
        center=np.median(y[m]);cut=max(12.,12.*medscatter(y[m]),520. if id=='c04' else 0.)
        m&=abs(y-center)<=cut
        ix=np.where(m)[0];ix=ix[np.argsort(t[ix])]
        gr=grouping(t[ix]);off=len(out);nmin=8 if not cls else 15
        if max(gr)+1<nmin:continue
        for j in np.unique(gr):
            z=ix[gr==j];w=1./(dy[z]**2+.25**2)
            if pipe=='flat':w=np.ones_like(w)
            w1=w/sum(w);ts=t[z]@w1;v=y[z]-center;mean=v@w1
            var=(v-mean)**2@w1
            independent=max(1./sum(w),var*(w1@w1))
            floor=1.35 if cls else .9
            e=np.sqrt(independent+floor**2)if pipe!='flat'else floor
            avg=[np.nanmedian(f)if np.any(np.isfinite(f))else np.nan for f in a[z].T]
            out.append((ts,mean,e,g,len(z),avg))
        info.append(dict(id=id,bank='cls6'if cls else BANK,variant=pipe,era=g,count=sum(grp==g),accepted=len(ix),nights=len(out)-off,
                         center=center,cut=cut,span=np.ptp(t[ix]),mad=medscatter(y[ix]),flags=' '.join(f'{int(flag)}={n}'for flag,n in sorted(Counter(get('Flag')[grp==g]).items())if np.isfinite(flag))))
    return out,info
def series(rows,id,pipe='primary',join=False):
    obs,info=pack(rows[0],id,pipe)
    if join:
        assert id=='c02'
        extra,more=pack(rows[1],id,pipe);obs+=extra;info+=more
    obs.sort(key=lambda x:x[0])
    host=next(x for x in science()if x['id']==id)
    if len(obs)<20:raise ValueError('insufficient historical data '+id+' '+pipe)
    return SimpleNamespace(id=id,host=host['host'],label=id+('_joint'if join else ''),join=join,pipe=pipe,star=host,info=info,t=np.array([z[0]for z in obs]),
        y=np.array([z[1]for z in obs]),err=np.array([z[2]for z in obs]),era=np.array([z[3]for z in obs]),n=np.array([z[4]for z in obs]),act=np.array([z[5]for z in obs]))
def restrict(s,m):
    a=vars(s).copy()
    for k in ('y','t','err','era','act','n'):a[k]=a[k][m]
    return SimpleNamespace(**a)
def getdata():return audit(ALLOC)
def overview():
    rows=getdata();summary=[]
    for i in range(5):
        id='c%02d'%i
        for pipe in ('primary','DRS','lenient','native','flat'):
            s=series(rows,id,pipe,join=id=='c02');summary.extend(s.info)
            if pipe=='primary':print(s.host,len(s.t),sum(s.n),'MAD',round(medscatter(s.y),2),'sigma',round(np.median(s.err),2),*[(r['era'],r['count'],r['accepted'],r['nights'],r['flags'])for r in s.info])
    write(C/'reduction.csv',summary)
if __name__=='__main__':overview()
