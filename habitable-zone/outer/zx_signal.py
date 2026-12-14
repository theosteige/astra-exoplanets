"""Count-only ZTF planning model using cross-matched public DR24 positions."""
from zx_public import *
from scipy.spatial import cKDTree
from scipy.special import gammainc
from sp_positions import move,vec
def rawcounts():
    pool=read(Z/'pool.csv.gz');parts=[];n=len(pool)
    inputs=[('first12',0,12)]+[('set%04d'%i,i,min(300,n-i))for i in range(12,n,300)]
    for label,first,nrows in inputs:
        p=FOLDER/(label+'.json');f=FOLDER/(label+'.csv.gz')
        info=json.loads(p.read_bytes())
        if dig(f)!=info['output']or info['roster']!=dig(Z/'pool.csv.gz')or info['n']!=nrows or info['start']!=first:raise ValueError('batch')
        if not info['params']['QUERY'].startswith('SELECT '+','.join(CAT+'.'+k for k in KEYS)+' FROM '+CAT+' '):raise ValueError('fields')
        rows=read(f)
        if any(list(r)!=KEYS for r in rows)or len(rows)!=info['count']:raise ValueError('shape')
        sub=pool[first:first+nrows]
        parts.append((sub,rows))
    return parts
def associate(parts):
    objs=[];sources=[];seen=set()
    for sub,q in parts:
        ra,dec,ux,uy=[np.array([num(r[k])for r in sub])for k in ['ra16','dec16','pmra','pmdec']]
        epochs=np.arange(2017.5,2026.,.5)
        p=np.vstack([move(ra,dec,ux,uy,e)for e in epochs])
        w=vec(np.array([num(v['ra'])for v in q]),np.array([num(v['dec'])for v in q]))
        sep,j=cKDTree(p).query(w);sep*=206265.
        grouped=defaultdict(list)
        for r,d,k in zip(q,sep,j):
            sid=sub[k%len(sub)]['source_id']
            if r['oid']in seen:raise ValueError('duplicate source assignment')
            seen.add(r['oid'])
            if not 0<=int(r['ngoodobsrel'])<=int(r['nobsrel']):raise ValueError('count')
            x=dict(source_id=sid,oid=r['oid'],fid=r['fid'],field=r['field'],ccd=r['ccdid'],qid=r['qid'],good=int(r['ngoodobsrel']),nall=int(r['nobsrel']),sep=round(d,5))
            grouped[sid].append(x);objs.append(x)
        for t in sub:
            s=grouped[t['source_id']];near=[x for x in s if x['sep']<=.80]
            field=Counter((x['fid'],x['field'])for x in near)
            ambiguous=any(n>1 for n in field.values())
            m=dict(t,found=len(s),close=len(near),ambiguous=int(ambiguous),possible_neighbor=int(any(x['sep']>.80 for x in s)))
            for numband,key in [('2','r'),('3','i')]:
                a=[z['good']for z in near if z['fid']==numband]
                m[key+'_max']=max(a or [0]);m[key+'_sum']=sum(a)
            m['nmax']=m['r_max']+m['i_max'];m['nsum']=m['r_sum']+m['i_sum'];sources.append(m)
    return sources,objs
def model(sources):
    a=[r for r in sources if not r['ambiguous']and r['nmax']>0];print('rows',len(sources),'usable',len(a),'ambiguous',sum(t['ambiguous']for t in sources))
    q=np.array([t['nmax']for t in a])
    print('max-field total',np.percentile(q,[0,25,50,75,90,95,99,100]),'range',sum(q>1000),sum(q>2000))
    r,m,g,v,h=[np.array([num(t[k])for t in a])for k in ['radius','mass','G','pin','pout']]
    p=v[:,None]*(h/v)[:,None]**((np.arange(48)+.5)/48.)
    duration=1.8149*.80*r[:,None]*(p/m[:,None])**(1./3.)/24.
    rows=[];out=[];w=np.zeros((len(a),4))
    for ct in ['nmax','nsum']:
        n=np.array([t[ct]for t in a]);mu=duration/p*n[:,None]
        for rp in (1.,1.6,2.,2.5):
            depth=(rp*.0091577/r)**2*1.e6
            geom=(r[:,None]+rp*.0091577)/215.032/(m[:,None]*(p/365.2568983)**2)**(1./3.)
            for noise in (5000.,10000.,20000.,30000.,'proxy'):
                sd=np.clip(9000.*10**(.27*(g-15.)),7000.,65000.)if noise=='proxy'else np.full_like(r,noise)
                z=depth[:,None]/sd[:,None]*np.sqrt(mu)
                for use,sig,low in [('discover',8.,3),('confirm',5.,2)]:
                    k=np.maximum(low,np.ceil((sig*sd/depth)**2))
                    prob=np.mean(gammainc(k[:,None],mu)*geom,axis=1)
                    rows.append(dict(scenario=ct,rp=rp,sigma=noise,role=use,n_measure=round(float(np.median(n)),3),n_qual=int(sum(np.median(z,axis=1)>=sig)),n_at_inner=int(sum(z[:,0]>=sig)),expected=float(sum(prob))))
                    if ct=='nmax'and noise=='proxy'and rp in [1.6,2.5]:
                        j=0 if rp==1.6 else 2
                        w[:,j+(use=='confirm')]=prob
    for x,row in zip(a,w):out.append(dict(source_id=x['source_id'],G=x['G'],rmax=x['r_max'],imax=x['i_max'],nmax=x['nmax'],d16=row[0],t16=row[1],d25=row[2],t25=row[3]))
    print([(x['rp'],x['sigma'],x['role'],x['n_qual'],round(x['expected'],5))for x in rows if x['scenario']=='nmax'and x['sigma']in [10000.,'proxy']and x['rp']in [1.6,2.5]])
    return rows,out
def forecast(folder):
    t,x=associate(rawcounts());print('associations',len(x));rows,out=model(t)
    for label,data in [('coverage',t),('matches',x),('scenarios',rows),('priorities',out)]:write(folder/(label+'.csv.gz'),data)
if __name__=='__main__':forecast(Z)
