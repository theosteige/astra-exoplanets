"""Ideal photon-limited gain for finite integration, without opening any photometry."""
from pathlib import Path
import gzip,csv,collections,math,json
import numpy as np,pandas as pd
D=Path('design');W=Path('findings/minute')
labels=['deep','fill','relay','m67','triplet','serendip','reseed','left19','tail19','singlefold','coherent','optics','everest','everest2','precision','nearby','primary','latek','external','blocked']

def ramp(x):
 b=np.clip(x+.5,0.,1.);f=.13
 return (np.minimum(b,f)**2-np.maximum(b+f-1.,0.)**2)/(2.*f)+np.maximum(b-f,0.)
def energy(d,dt):
 # Uniform phase analytic square integral by midpoint quadrature.
 x=(np.arange(128)+.5)/128.
 u=(x[None,:]-.5)*(d[:,None]+dt)
 h=(ramp((u+.5*dt)/d[:,None])-ramp((u-.5*dt)/d[:,None]))*d[:,None]/dt
 return np.mean(h*h,axis=1)*(d+dt)
def gain(r,m,prv,pem):
 p=np.geomspace(prv,pem,34)[:,None]
 dur=1.815*r*(p/m)**(1/3.)*np.sqrt(1.-np.linspace(0,.96,26)[None,:]**2)/24.
 d=dur.ravel();lc=energy(d,.0204336);short=energy(d,.0204336/30.)
 u=np.sqrt(short/lc)
 return dict(median_minutes=np.median(d)*1440,typical_gain=np.median(u),p90_gain=np.quantile(u,.90),max_gain=u.max(),lc_under2=(d<.0408672).mean(),lc_under3=(d<.0613008).mean())
def main():
 short=pd.read_csv(W/'standard.csv.gz',dtype={'epic':str,'visit':str})
 by_ep={e:g for e,g in short.groupby('epic')};rows=[];used=set()
 known=set(pd.read_csv(D/'history.csv',dtype={'epic':str}).epic)
 allmatches=[]
 for source in labels:
    p=D/('sample.csv'if source=='primary'else source+'/sample.csv')
    t=pd.read_csv(p,dtype=str,keep_default_na=False)
    for row in t.to_dict('records'):
        e=row['epic']
        if e not in by_ep:continue
        g=by_ep[e]; sc=sorted(g[g.sc.eq(1)].visit.unique(),key=lambda x:int(x)if x.isdigit()else 0)
        k=sorted(g.visit.unique(),key=lambda x:int(x)if x.isdigit()else 0)
        if 'm'in row and 'mass'not in row:row['mass']=row['m']
        try:R,M,T,lo,hi=map(float,(row[x]for x in ['r','mass','t','prv','pem']))
        except (KeyError,ValueError):continue
        if not(.075<R<1 and .07<M<1.1 and lo>0 and hi>lo):continue
        train=row.get('train','').split();test=row.get('test','').split()
        allmatches.append(dict(epic=e,source=source,train=' '.join(train),test=' '.join(test),sc=' '.join(sc),D_match=' '.join(sorted(set(sc)&set(train))),T_match=' '.join(sorted(set(sc)&set(test)))))
        if e in used:continue
        v=dict(epic=e,source=source,tid=row['tid'],r=R,m=M,t=T,prv=lo,pem=hi,host=e in known or row.get('known')=='True',control=row.get('control',''),
           repeated=len(k)>1,sc_multiple=len(sc)>=2,campaigns=' '.join(k),sc=' '.join(sc),train=' '.join(train),test=' '.join(test),
           sc_early=bool(set(train)&set(sc)),sc_late=bool(set(test)&set(sc)),
           **gain(R,M,lo,hi))
        rows.append(v);used.add(e)
 a=pd.DataFrame(rows)
 assert len(a)==len(used)
 emit(W/'all.csv',a)
 emit(W/'matches.csv',pd.DataFrame(allmatches))
 print('all, repeat, both',len(a),a.repeated.sum(),a.sc_multiple.sum())
 b=a[a.repeated&~a.host]
 print(b.groupby('source').agg(N=('epic','size'),R=('r','median'),one=('sc_early','sum'),two=('sc_late','sum'),both=('sc_multiple','sum'),med=('typical_gain','median'),best=('typical_gain','max')).round(3).to_string())
 print('nonhost repeat',len(b),'earlier',sum(b.sc_early),'late',sum(b.sc_late))
 print(b[b.sc_early].sort_values('typical_gain',ascending=False)[['epic','source','r','t','campaigns','sc','median_minutes','typical_gain','p90_gain']].head(15).round(3).to_string(index=False))
 print('eligible concurrent',b[b.epic.isin(set(pd.read_csv(D/'deep/sample.csv',dtype=str).epic))][['epic','sc','sc_early','sc_late']].head(8).to_string(index=False))


import sys,io,hashlib,re
from nearby_catalog import pin
from block19_catalog import emit
classify_source=Path('findings/white_dwarfs/sources.json')
source=classify_source.parent/'repeated.csv'

def classify():
 out=W
 all0=list(csv.DictReader(io.StringIO(gzip.decompress((out/'short.csv.gz').read_bytes()).decode())))
 active=collections.defaultdict(set)
 for r in all0:
     have=any(re.fullmatch('GO[0-9]+_SC',q)for q in r['programs'].split('|'))
     r['visit']=r['visit'].rstrip('ab')if r['visit']in {'9a','9b'}else r['visit']
     r['sc']=int(have)
     if have:active[r['epic']].add(r['visit'])
 buf=io.StringIO()
 writer=csv.DictWriter(buf,fieldnames=list(all0[0]),lineterminator='\n')
 writer.writeheader()
 stars=collections.defaultdict(set)
 for r in all0:
     if r['epic'] in active:writer.writerow(r);stars[r['epic']].add(r['visit'])
 pin(out/'standard.csv.gz',gzip.compress(buf.getvalue().encode(),mtime=0))
 m=dict(standard=len(active),distinct_sc_assignments=sum(len(s)for s in active.values()),repeat=sum(len(s)>1 for s in stars.values()),both=sum(len(s)>1 for s in active.values()),not_standard=len({r['epic']for r in all0}-set(active)))
 pin(out/'totals.json',(json.dumps(m,indent=2)+'\n').encode());print(m)
 return m
def higher():
    s=pd.read_csv(W/'standard.csv.gz');g=s[s.sc.eq(1)]
    w=pd.read_csv(source);n=g.groupby('epic').visit.nunique()
    assert len(w[w['count']>=2])==45 and set(w[w['count']>=2].epic).issubset(set(n[n>=2].index))
    assert set(g[g.epic==211332457].visit)=={5,18}and set(g[g.epic==212178513].visit)=={5}
    assert 211904757 not in set(g.epic)
    summary=pd.read_csv(W/'all.csv');x=summary.query('repeated and sc_early and not host')
    assert len(x)==23 and len(x[x.sc_late])==8
    print('Median S/N gain',x.typical_gain.median())
    v=pd.read_csv('findings/triplet/injections.csv').query('epic==211332457').copy()
    def amp(d):return np.sqrt(energy(d,.0204336/30.)/energy(d,.0204336))
    v['gain']=amp(v.duration.values);v['optimistic_snr']=v.gain*v.raw_snr
    emit(W/'projection.csv',v)
    print(v[v.sign==1].groupby('rad').agg(count=('gain','size'),med=('gain','median'),n8=('raw_snr',lambda u:sum(u>=8)),sc8=('optimistic_snr',lambda u:sum(u>=8))).round(4).to_string())
    a=pd.read_csv('findings/triplet/summit.csv')
    y=a[a.epic.eq(211332457)&a.sign.eq(1)].copy()
    y['gain']=amp(y.duration.values);y['optimistic_z']=y.gain*y.z
    emit(W/'event_projection.csv',y)
    print(y[['duration','gain','optimistic_z']].head(1).to_string())
def retrieve():
    # Optional source replay. This is the public approved-program list only.
    import requests,shutil
    label=json.loads((W/'source.json').read_bytes())
    assert label['url']=='https://keplergo.github.io/KeplerScienceWebsite/data/GO_all_campaigns_to_date.csv'
    assert label['sha256']==json.loads(classify_source.read_bytes())['inputs'][1]['sha256']
    assert shutil.disk_usage('.').free>128*2**20
    r=requests.get(label['url'],timeout=(7,60));r.raise_for_status();assert hashlib.sha256(r.content).hexdigest()==label['sha256']
    def rows():
        for z in csv.reader(io.StringIO(r.content.decode('utf-8-sig'))):
            if len(z)==6 and re.fullmatch('2[0-9]{8}',z[0]) is not None:yield tuple(f.strip()for f in z)
    ids={e for e,a,b,x,k,c in rows()if 'SC'in k}
    buf=io.StringIO();w=csv.writer(buf,lineterminator='\n')
    w.writerow(['epic','ra','dec','kp','programs','visit','sc'])
    for e,a,b,x,k,c in rows():
        if e in ids:w.writerow([e,a,b,x,k,c,int('SC'in k)])
    assert gzip.decompress((W/'short.csv.gz').read_bytes())==buf.getvalue().encode()
if __name__=='__main__':
    if '--check'in sys.argv:
        for p,h in json.loads((W/'sha256.json').read_bytes()).items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
    if '--catalog'in sys.argv:retrieve()
    m=classify();main();higher()
    if '--manifest'in sys.argv:
        files={p for p in W.rglob('*')if p.is_file()and p.name!='sha256.json'}
        files.update(D/('sample.csv'if key=='primary'else key+'/sample.csv')for key in labels)
        files.update({classify_source,source,Path('minute_power.py'),D/'history.csv',Path('findings/triplet/injections.csv'),Path('findings/triplet/summit.csv')})
        pin(W/'sha256.json',(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in sorted(files)},indent=2)+'\n').encode())
