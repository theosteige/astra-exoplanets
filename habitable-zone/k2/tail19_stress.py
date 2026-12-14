"""Discovery-only C12 contemporaneous and individual-cadence sensitivity checks."""
import gzip,math
import numpy as np
import pandas as pd
from tail19_aliases import SEAL,allow,regular,inputs,pin
from tail19_data import FOLD,DEST
from tail19_quality import OUT
from precision_stress import fit
from singlefold_kernel import CAD,shape
from latek_candidates import sph

CLASSES=['base','matched']


def save(name,rows,compressed=False):
    b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.11g').encode()
    p=FOLD/'stress'/(name+'.csv')
    if compressed:p=p.with_suffix('.csv.gz');b=gzip.compress(b,mtime=0,compresslevel=6)
    pin(p,b)


def data():
    work=allow(SEAL);all={}
    for e,(r,v)in work.items():
        if r.train!=(12,):continue
        t,a,b,_=inputs(e,12)
        cleaned,m=regular(r,a,b)
        if not cleaned:continue
        all[e]=cleaned
    assert len(all)==143
    lst=pd.read_csv(DEST/'sample.csv').set_index('epic').loc[list(all)]
    return all,sph(lst,'ra16','dec16')


def signed(k,p,degree=1,span=3.5,kill=None):
    _,t,y,n=p[:4]
    if kill is not None:
        q=np.ones(len(t),bool);q[kill]=False
        t,y=t[q],y[q]
    return fit(t,y,n,k['tc'],k['d'],k['sign'],degree,span)


def individual(k,seq):
    _,t,y,n=seq[:4]
    ids=np.flatnonzero(shape(t-k['tc'],k['d'])>.10)
    row=dict(**k,n_core=len(ids))
    z=signed(k,seq)
    if z is None:return row
    row.update(z=z['z'],error=z['error'],depth=z['depth'],snr_peak=z['max_contribution'],nearby_z=z['near_flare'])
    loo=[signed(k,seq,kill=i)for i in ids]
    row['bad_delete']=sum(m is None for m in loo)
    candidates=[m for m in loo if m is not None]
    if candidates:
        a=min(candidates,key=lambda m:m['z'])
        row.update(min_z=a['z'],min_depth=a['depth'],min_error=a['error'])
    alt=signed(k,seq,degree=2,span=4.25)
    if alt is not None:row.update(quad_z=alt['z'],quad_depth=alt['depth'],quad_error=alt['error'])
    return row


def evaluate(k,obs,dist):
    row=[]
    for i,(e,x)in enumerate(obs.items()):
        if e==k['epic']:continue
        t,y=x[0]
        p=(12,t,y,np.hypot(.75*x[1][0][3],.25*x[2][0][3]))
        z=signed(k,p)
        if not z:continue
        row.append(dict(**k,other=e,separation=dist[i],z=z['z'],support=z['support'],depth=z['depth']))
    order=sorted(row,key=lambda v:(v['separation'],v['other']))
    info=dict(**k,matched_near=len(row))
    for m,tag in [(12,'near'),(len(row),'full')]:
        z=np.array([v['z']for v in order[:m]])
        if not len(z):continue
        info[tag+'_median']=np.median(z)
        info[tag+'_z']=sum(np.clip(z,-2.5,2.5))/np.sqrt(len(z))
        info[tag+'_pos']=sum(z>2.5);info[tag+'_neg']=sum(z<-2.5)
    return info,row


def summarize(x,d):
    t=np.array([v['tc']for v in x])
    for prefix in ['','quad_','min_']:
        rows=[v for v in x if prefix+'depth'in v]
        if not rows:continue
        weight=np.array([v[prefix+'error']**-2 for v in rows])
        z=np.array([v[prefix+'depth']for v in rows])
        d[prefix+'n']=len(rows)
        d[prefix+'stack']=(weight@z)/np.sqrt(sum(weight))
        d[prefix+'ppm']=(weight@z)/sum(weight)
        d[prefix+'chi2']=sum(weight*(z-d[prefix+'ppm'])**2)/max(1,len(rows)-1)
        d[prefix+'least']=min(z*np.sqrt(weight))
        d[prefix+'drop']=min((weight@z-weight*z)/np.sqrt(np.maximum(1.e-30,sum(weight)-weight)))
    d['failed_removal']=sum(v.get('bad_delete',0) for v in x)
    d['worst_point']=max((v['snr_peak']for v in x if 'snr_peak'in v),default=np.nan)
    return d


def main():
    obs,pts=data()
    jobs=[];other=[];field=[];details=[];results=[]
    for folder,name in [(FOLD,'base'),(OUT,'matched')]:
        x=pd.read_csv(folder/'leaders.csv')
        x=x[(x.sign==1)|(x.rank_score>=6.)]
        for row in x.itertuples():
            e=row.epic;sg=row.sign
            if e not in obs:continue
            pred=row.first+round((3540.145-row.first)/row.p)*row.p
            label=dict(method=name,epic=e,sign=sg,p=row.p,first=row.first,d=row.d,
                       t19=pred,inside=bool(3536.518<pred<3543.773))
            _,a,b=obs[e]
            index=list(obs).index(e)
            sep=3600.*np.degrees(2.*np.arcsin(np.minimum(1.,np.linalg.norm(pts-pts[index],axis=1)/2.)))
            stars=[];raw={'FCOR':[],'SFF':[]}
            for j in range(int(np.ceil((a[0][1][0]-row.first)/row.p)),1+int(np.floor((a[0][1][-1]-row.first)/row.p))):
                k=dict(**label,cycle=j,tc=row.first+j*row.p)
                w,v=evaluate(k,obs,sep);other.extend(v);field.append(w);stars.append(w)
                for source,seq in [('FCOR',a[0]),('SFF',b[0])]:
                    m=individual(dict(**k,source=source),seq)
                    raw[source].append(m);details.append(m)
            for src,d in raw.items():
                result=summarize(d,dict(**label,source=src))
                result['max_common']=max((v['full_z']for v in stars if 'full_z'in v),default=np.nan)
                result['max_near']=max((v['near_z']for v in stars if 'near_z'in v),default=np.nan)
                results.append(result)
            print(name,e,sg,round(pred,4),flush=True)
    for n,arr in [('results',results),('events',details),('field',field),('references',other)]:save(n,arr,n=='references')


if __name__=='__main__':main()
