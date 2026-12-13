"""Allocate complete visit bundles before flux retrieval. CHEOPS versions never span train and test."""
from ch_inventory import C,write,read,digest,now,sep
from kb_split import geometry,legacy
from pathlib import Path
import collections,math,os,datetime,json
def group(visits):
    bundles=[];end=0.
    for x in sorted(visits,key=lambda v:float(v['bjd_start'])):
        if float(x['bjd_start'])>end+.55:bundles.append([])
        bundles[-1].append(x);end=max(end,float(x['bjd_end']))
    return bundles
def main():
    assert not (C/'allocation.json').exists()
    H=Path(os.environ['HIST'])
    hosts={x['tic']:x for x in read(C/'matched.csv')if not x['excluded']}
    prior={r['tic']:r for r in read('target_list.csv')}
    trans={r['tic']for r in read(H/'results/ps_compact.csv')if r['tran_flag']=='1'}
    for t in hosts:
        if t in trans and hosts[t]['source']=='rv':hosts[t]['source']='transiting'
    assert len(hosts)==99 and '175261852'not in hosts
    visits=collections.defaultdict(list)
    for x in read(C/'unique.csv'):
        if x['tic']in hosts:visits[x['tic']].append(x)
    left={}
    for t,h in hosts.items():
        for other,b in {**prior,**hosts}.items():
            if t==other:continue
            d=sep(float(h['ra']),float(h['dec']),float(b['ra']),float(b['dec']))
            if d<140:left[t]='close_'+other
    old,used,uncertain=legacy(hosts)
    geo,seen=geometry(hosts)
    secs=collections.defaultdict(set)
    for t,s in set(geo)|set(seen)|set(old):secs[t].add(s)
    short=[];cover=[];summary=[]
    for t,h in hosts.items():
        groups=group(visits[t]);ng=len(groups)
        # Every fourth interior group, retaining first and last for discovery.
        keep={i for i in range(1,ng-1)if i%4==2} if ng>=4 and float(h['span_hr'])>=45. else set()
        nowch=[]
        for i,bundle in enumerate(groups):
            for x in bundle:
                nowch.append(dict(**x,visit_group=i,role='reserve'if i in keep else 'discovery'))
        cover.extend(nowch);st=[]
        for s in sorted(secs.get(t,[])):
            k=t,s;file=seen.get(k,old.get(k,{}).get('file',''))
            if file and (H/'data/prep'/f'{t}.npz').exists():used[k].add('earlier_2min')
            where=geo.get(k,{q:''for q in ('camera','ccd','x','y')})
            role='new'
            if k in old:
                if old[k]['discovery']=='True':role='discovery'
                elif old[k]['role']=='test':role='reserve'if not used[k]and t not in uncertain else'blocked'
                else:role='blocked'
            elif used[k]or t in uncertain:role='discovery'
            if t in left:role='blocked'
            st.append(dict(tic=t,sector=s,method='2min'if file else'qlp',file=file,**where,legacy=old.get(k,{}).get('role',''),history=' '.join(sorted(used[k]))or('uncertain'if t in uncertain else''),role=role))
        if not any(v['role']=='reserve' for v in st)and any(v['role']=='new'for v in st):
            avail=[v for v in st if v['role']=='new']
            train=sum(v['role']=='discovery' for v in st)
            if not keep or len(avail)+train>=3:
                max(avail,key=lambda r:(r['method']=='2min',r['sector']))['role']='reserve'
        for v in st:
            if v['role']=='new':v['role']='discovery'
            if v['role']=='reserve':assert not v['history']and v['legacy']!='discovery'
            if v['role']=='discovery':assert v['legacy']!='test'
        short.extend(st)
        summary.append(dict(**h,tess_block=left.get(t,''),ngroups=ng,ncheops_train=sum(v['role']=='discovery'for v in nowch),ncheops_test=sum(v['role']=='reserve'for v in nowch),ntess_train=sum(v['role']=='discovery'for v in st),ntess_test=sum(v['role']=='reserve'for v in st)))
    assert not set((x['tic'],x['visit_group']) for x in cover if x['role']=='reserve')&set((x['tic'],x['visit_group'])for x in cover if x['role']=='discovery')
    write('hosts.csv',summary);write('visits.csv',cover);write('tess.csv',short)
    counts=dict(stars=len(hosts),versions=len(cover),groups=sum(x['ngroups']for x in summary),cheops=dict(collections.Counter(v['role']for v in cover)),tess=dict(collections.Counter(v['role']for v in short)),reserve=sum(x['ncheops_test']+x['ntess_test']>0 for x in summary),near=left)
    print(counts,flush=True)
    (C/'plan.json').write_text(json.dumps(dict(utc=now(),counts=counts,inputs={f:digest(f)for f in ['target_list.csv','split.csv','prior_access.csv','deeper/downloads.csv','late/downloads.csv']}),indent=2)+'\n')
if __name__=='__main__':main()
