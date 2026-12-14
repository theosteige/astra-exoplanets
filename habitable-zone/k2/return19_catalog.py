"""Use static product IDs, independent roster masks and focal-plane geometry only."""
from pathlib import Path
import json,sys,gzip
import numpy as np
import pandas as pd
import K2fov
from K2fov import fields
from acquire import A,D,sha
from check_products import address
from host_inventory import DEST as CAT,pin
from tail19_plan import geometry,DEST as SHORT,COORD,sph
from tail19_power import CASES
from nearby_catalog import guard

DEST=D/'return19'
AGES=(0.,14.,16.,19.,22.,27.,28.)
TARGETS=set(map(str,CASES))
SIZE=20
NAMES={'GJ1103','PM_J09553-2715','Gl299','PM_J18482+0741','GJ3877','GJ4274','Gl699'}


def save(k,x):
    pin(DEST/(k+'.csv'),x.to_csv(index=False,lineterminator='\n',float_format='%.14g').encode())


def catalog():
    dtype={'epic':str,'tid':str,'Gaia':str}
    z=geometry(pd.read_csv(CAT/'assessed.csv.gz',dtype=dtype).query('cohort=="C19"')).reset_index(drop=True)
    p=CAT/'refreshed_masks.csv.gz'
    y=pd.read_csv(p,dtype={'epic':str}).set_index('epic').loc[list(z.epic)]
    z['guard_min']=y[[k for k in y if k.endswith('_arcsec')]].min(axis=1).to_numpy()
    assert (z[z.epic.isin(TARGETS)].disjoint).all()
    ok=z.disjoint&(z.guard_min>=315.+z['pad'])&z.prior.isna()&z.kp.between(13.5,17.4)
    z=z[ok].copy().reset_index(drop=True)
    assert TARGETS<=set(z.epic)
    for c in (12,19):
        k=fields.getKeplerFov(c)
        a,b,d=k.getChannelColRowList(z.ra16.values,z.dec16.values)
        z['channel'+str(c)]=a.astype(int);z['col'+str(c)]=b;z['row'+str(c)]=d
    z['module']=(z.channel19-1)//4
    channels=z[z.epic.isin(TARGETS)].channel19
    assert set(channels)=={29,64}
    z=z[z.module.isin([7,15])]
    assert (z.channel12[z.epic.isin(TARGETS)]!=z.channel19[z.epic.isin(TARGETS)]).all()
    return z.reset_index(drop=True)


def extra(z,root):
    meta={'fov':K2fov.__version__,'guard_years':AGES,'size_per_target':SIZE,'masks':{}}
    for name,path,cols,lim in [
        ('tail19',SHORT/'sample.csv',COORD,315.),
        ('NGTS',root/'ttv/ngts/roster.csv',(None,'tic','source_id','ra','dec'),315.),
        ('mirrors',root/'ttv/ngts/mirror/all_guard.csv',(None,None,None,'ra','dec'),315.),
        ('alternate',root/'ttv/ngts/mirror/verified.json',(None,None,None,'ra','dec'),315.),
        ('CORALIE',root/'outer/coralie/grouped.csv',(None,None,None,'ra','dec'),400.),
        ('SPIROU',root/'outer/spirou/guard.csv',(None,'tic','source_id','ra16','dec16'),400.)]:
        m=pd.read_json(path)if path.suffix=='.json'else pd.read_csv(path,dtype=str)
        if name=='SPIROU':
            m=m[m.target_name.isin(NAMES)]
            assert set(m.target_name)==NAMES
        sep,dup,stop=guard(z,m.copy(),cols,lim,AGES)
        if name=='tail19':
            stop|=sep<lim+z['pad'].to_numpy()+pd.to_numeric(m['pad']).max()
        meta['masks'][name]=dict(sha256=sha(path.read_bytes()),limit=lim,n=len(m))
        z[name+'_guard']=stop;z[name+'_arcsec']=sep
    return z,meta


def run(root):
    z,info=extra(catalog(),root);prefs=[]
    x=z[z.epic.isin(TARGETS)].copy()
    assert len(x)==2
    skip=z[[k for k in z if k.endswith('_guard')]].any(axis=1)
    assert not z[z.epic.isin(TARGETS)][[k for k in z if k.endswith('_guard')and k!='tail19_guard']].any().any()
    old=[str(p.relative_to(A))for p in A.rglob('*')]
    m=z[~skip].copy()
    m=m[[not any(e in k for k in old)for e in m.epic]].copy()
    ids=set(gzip.decompress((CAT/'c19_ids.txt.gz').read_bytes()).decode().splitlines())
    assert set(m.epic)<=ids and TARGETS<=ids
    points=sph(z,'ra16','dec16')
    choices=[];assigned=[];flags=[]
    for i,host in x.iterrows():
        q=m[m.module==host['module']].copy()
        q['sep_degree']=np.degrees(2.*np.arcsin(np.minimum(1.,np.linalg.norm(points[q.index]-points[i],axis=1)/2.)))
        q['delta_kp']=abs(q.kp-host.kp)
        q['same_channel']=q.channel19==host.channel19
        q['loss']=q.delta_kp+.38*q.sep_degree-1.40*q.same_channel
        q=q.sort_values(['loss','epic'])
        picked=0
        for j,r in q.iterrows():
            v=z.loc[choices]
            lo=1.e6
            if len(v):
                sep=3600.*np.degrees(2.*np.arcsin(np.minimum(1.,np.linalg.norm(points[choices]-points[j],axis=1)/2.)))
                lo=min(sep-v['pad'].to_numpy()-r['pad'])
            take=lo>=315. and r.tid not in set(v.tid)and r.Gaia not in set(v.Gaia)and picked<SIZE
            flags.append(dict(epic=r.epic,host=host.epic,peer_lower=lo,selected=take,loss=r.loss))
            if not take:continue
            picked+=1;choices.append(j)
            assigned.append(dict(**r.to_dict(),host=host.epic,slot=picked,campaign=19,role='comparison',
                          source=address(int(r.epic),19,'mast')))
        print(host.epic,len(q),picked)
        assert picked==SIZE
    w=pd.DataFrame(assigned)
    assert w.epic.is_unique and not set(w.epic)&TARGETS and w.tid.is_unique and len(w)==2*SIZE
    x['source']=[address(int(e),19,'mast')for e in x.epic]
    x['role']='test';x['campaign']=19
    keys=['epic','tid','Gaia','tm_name','ra','dec','pmra','pmdec','ra16','dec16','kp','Tmag','t','r','contratio',
          'channel12','channel19','row19','col19','role','campaign','source','guard_min']
    keys+= [k for k in z if k.endswith('_arcsec')]
    save('sample',w[keys+['host','slot','same_channel','delta_kp','sep_degree','loss']])
    save('targets',x[keys]);save('selection',pd.DataFrame(flags))
    for k,q in w.groupby('host'):
        print(k,'same channel',q.same_channel.sum(),'median absolute dKp',q.delta_kp.median())
    print('Minimum previous angular exclusion',w.guard_min.min(),'pair',min(a['peer_lower']for a in flags if a['selected']))
    pin(DEST/'guards.json',(json.dumps(info,indent=2)+'\n').encode())
    print('SHA-256',sha((DEST/'sample.csv').read_bytes()))


if __name__=='__main__':run(Path(sys.argv[1]))
