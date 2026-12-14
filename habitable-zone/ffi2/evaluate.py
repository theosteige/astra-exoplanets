"""Collect exploratory signed screens. Nothing here estimates a planet probability."""
from geography import *
import gzip
from collections import Counter
def fields(g,star,m,t,idx):
    seed=t['seed'];ap=t.get('ap',{});psf=t.get('psf',{});raw=t.get('unfiltered',{})
    out=dict(source_id=g,survey_id=m['survey_id'],index=idx,tic=m['tic'],tier=star.tier,lane=star.lane,npts=m['npts'],nvisit=m['nvisit'],ntars=m['n_tars'],periodic=m['n_periodic'],hrppm=m['hour_ppm'],mag=star.tmag,rad=star.rad,pmag=star.noise,pv=star.p_venus,pe=star.p_mars,discovery=star.dn,reserve=star.hn,rank=seed['rank'],seed_rp=seed['rp'],seed_nsig=seed['nsig'],seed_span=seed['span'],sep=star.nearest)
    for k in 'sign period epoch dur ing rp flux ratio n nsec z adjusted drop adjdrop adjsec chi scale maxw npos short secondary parity opposite zpos zneg depth err nphase'.split():out[k]=t.get(k)
    y=out
    for q,name in [(ap,'ap'),(psf,'psf'),(raw,'raw')]:
        y[name]=q.get('z',0.);y[name+'_ppm']=q.get('depth',0.)*1e6;y[name+'_err']=float(q.get('err')or 0.)*1e6
    if y['ap_err']and y['psf_err']:y['excess']=abs(y['ap_ppm']-y['psf_ppm'])/np.hypot(y['ap_err'],y['psf_err'])
    else:y['excess']=None
    ev=np.array(t['events'])
    for branch,lbl in [(ev[:,0]<=55,'tglc'),(ev[:,0]>55,'tars')]:
        num,w=ev[branch,5:].sum(axis=0)
        y[lbl]=float(num/np.sqrt(w))if w>0 else None
        y[lbl+'_count']=int(sum(branch))
    y['raw_ppm']=raw.get('depth',0)*1e6
    y['pred_test_z']=star.test_z24*(y['rp']/2.4)**2*(star.refper/y['period'])**(1/3)
    y['events_pred']=star.hn*19./y['period']
    y['duration_discovery']=sum(e[3]for e in t['events'])
    flags=[]
    def flag(name,test):
        if test:flags.append(name)
    flag('period',y['period']<.97*y['pv']or y['period']>1.03*y['pe'])
    flag('oversize',y['rp']>2.65)
    flag('thin',y['n']<3 or y['nsec']<2 or y['npos']<.60*y['n'])
    flag('strength',y['adjusted']<6.0 or y['adjdrop']<3.7 or y['adjsec']<2.40)
    flag('single',y['maxw']>.77)
    flag('scatter',y['chi']>max(2.6,1.+2.9*np.sqrt(2./max(1,y['n']-1)))*y['scale']**2)
    flag('short',y['short']>=4.25)
    flag('parity',abs(y['parity']or 0.)>3.45 or y['secondary']>3.45)
    flag('raw',y['raw']<.50*y['adjusted'] or y['raw_ppm']<=0)
    flag('consistency',(y['excess']or 0.)>2.65 or min(y['ap'],y['psf'])<1.2)
    flag('coherence',y['seed_span']<80 and y['n']<5)
    flag('duration',y['ratio']>1.225 or y['ratio']<.48)
    flag('inverted',y['opposite']>max(8.0,1.08*y['rank']))
    flag('test',y['events_pred']<1.5)
    y['flags']=' '.join(flags)or'-'
    y['merit']=.46*y['adjusted']+.27*y['adjdrop']+.27*y['rank']-.5*max(0,y['opposite']-y['rank']-.4)-.22*max(0,abs(y['parity']or 0)-2.2)-.28*max(0,y['scale']-1.)+.28*min(1.,y['pred_test_z']/7.)
    return y
def frame(folder='checks'):
    roster={int(r.source_id):r for r in pd.read_csv('roster.csv').itertuples()}
    rows=[];counts=Counter()
    for f in sorted(Path(folder).glob('*.json.gz')):
        d=json.loads(gzip.decompress(f.read_bytes()));m=d['metrics'];g=m['source_id']
        counts['checked']+=1
        if m['skip']:counts[m['skip']]+=1;continue
        counts['scored']+=1
        for i,t in enumerate(d['tests']):rows.append(fields(g,roster[g],m,t,i))
    df=pd.DataFrame(rows).sort_values(['merit','survey_id'],ascending=[False,True])
    return df,dict(counts)
def report(d,c,key='summary',limit=15):
    d.to_csv(key+'.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    print(c,'trials',len(d))
    for sgn in [1,-1]:
        base=d[(d.sign==sgn)&(d.period>=d.pv)&(d.period<=d.pe)&(d.rp<=2.5)&(d.n>=3)&(d.nsec>=2)].copy()
        y=base.drop_duplicates('source_id')
        good=base[base['flags']=='-'].drop_duplicates('source_id')
        print('sign',sgn,'HZ',len(y),'seed rank ≥6.5',sum(y['rank']>=6.5),'adjusted ≥7',sum(y.adjusted>=7),'filtered',len(good),'above6.3 merit',sum(good.merit>=6.3))
        cols='survey_id tic index period dur rp flux n nsec tglc tars rank adjusted adjdrop adjsec opposite raw ap psf parity short secondary pred_test_z merit flags'.split()
        if len(good):print(good[cols].head(limit).round(2).to_string(index=False))
        print('top flagged',sgn)
        print(y[y['flags']!='-'][cols].head(5).round(2).to_string(index=False))
if __name__=='__main__':
    folder=sys.argv[1]if len(sys.argv)>1 else 'checks'
    report(*frame(folder),*sys.argv[2:3])
