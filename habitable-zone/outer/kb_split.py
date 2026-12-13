"""Build a metadata-only K2 / TESS / CHEOPS allocation. No file with flux is opened."""
from pathlib import Path
import csv, sys, os, math, re, json, collections
from kb_inventory import OUT as K, read, digest, names, now, write
import numpy as np
prior=Path(os.environ['HIST'])
sys.path.insert(0,str(prior/'.deps'))
import tess_stars2px as t2p
import pyarrow.parquet as pq
def legacy(st):
    old={(r['tic'],int(r['sector'])):r for r in read('split.csv') if r['tic'] in st}
    used=collections.defaultdict(set)
    for path in ('deeper/downloads.csv','late/downloads.csv'):
        for r in read(path):
            if r['tic'] in st and r['role']=='discovery':
                used[r['tic'],int(r['sector'])].add(path)
    for r in read('prior_access.csv'):
        if r['tic'] in st and r['history']:used[r['tic'],int(r['sector'])].add('prior_access')
    for path in sorted((prior/'results/extra_sectors').glob('*_lock.csv')):
        for r in read(path):
            if r.get('tic') in st and r.get('sector'):used[r['tic'],int(r['sector'])].add('earlier_'+path.name)
    uncertain=set()
    for t in st:
        for sub in ('sparse','focused','tpf','lc','dv'):
            d=prior/'data'/sub/t
            if not d.is_dir():continue
            for p in d.rglob('*'):
                if not p.is_file():continue
                m=re.match(r'^(?:qlp-s|tp_|ffi_|fast|spoc-s|s)?(\d{1,4})\.(?:fits|txt|npz|wcs|hdr|json)',p.name)
                if m:used[t,int(m[1])].add(sub)
                elif sub in ('sparse','focused','tpf') and re.search(r'(?:\.npz|\.fits)$',p.name) and not re.match(r'^(?:sm_|tess[0-9]+-prf|poss|[0-9]+_[0-9]+)',p.name):uncertain.add(t)
    for key,r in old.items():
        if r['discovery']=='True' or r['was_used']=='True':used[key].add('outer')
    return old,used,uncertain
def geometry(stars):
    seen={}
    for i in range(1,110):
        p=prior/'data/index'/f's{i:04d}.parquet'
        for r in pq.read_table(p,columns=['tic','file'],use_threads=False,filters=[('tic','in',list(map(int,stars)))]).to_pylist():
            seen[str(r['tic']),i]=r['file']
    v=t2p.tess_stars2px_function_entry(np.array(list(map(int,stars))),np.array([float(r['ra'])for r in stars.values()]),np.array([float(r['dec'])for r in stars.values()]))
    geo={}
    for t,s,cm,cd,x,y in zip(v[0],v[3],v[4],v[5],v[6],v[7]):
        if 1<=s<=110:geo[str(int(t)),int(s)]=dict(camera=int(cm),ccd=int(cd),x=x,y=y)
    return geo,seen
def prerefs(stars):
    data=prior/'ref/k2.dat'
    assert digest(data)==json.loads((K/'inventory.json').read_bytes())['public']['k2pandc']['sha256']
    cols='pl_name k2_name epic_candname disposition default_flag disc_pubdate pl_orbper pl_orbpererr1 pl_orbpererr2 pl_tranmid pl_tranmiderr1 pl_tranmiderr2 pl_trandur pl_trandep pl_rade pl_bmasse'.split()
    ref=[];ne={r['epic']:t for t,r in stars.items()};count=collections.defaultdict(set)
    for r in read(data):
        e=names(r['epic_hostname'])
        if e not in ne:continue
        ref.append(dict(epic=e,tic=ne[e],**{k:r[k]for k in cols}))
        if r['disposition'] in ('CONFIRMED','CANDIDATE'):count[e].add(r['pl_name'] or r['epic_candname'])
    write('k2_prior.csv',ref)
    return count
def main():
    assert not (K/'roster.json').exists()
    for p,h in json.loads((K/'inventory.json').read_bytes())['files'].items():assert digest(p)==h
    st={r['tic']:r for r in read(K/'eligible.csv')};assert len(st)==278
    namesets=prerefs(st)
    old,used,uncertain=legacy(st)
    cheops=collections.Counter(r['tic'] for r in read(K/'cheops.csv'))
    geo,seen=geometry(st)
    allsec=collections.defaultdict(set)
    for t,s in set(old)|set(seen)|set(geo):allsec[t].add(s)
    oldtargets={r['tic']:r for r in read('target_list.csv')}
    flagged={'211529065':'ffi_114as','211663688':'ffi_123as','211741619':'ffi_129as'}
    for t,r in st.items():
        for t2,v in dict(oldtargets,**st).items():
            if t==t2:continue
            sep=3600*math.hypot(math.remainder(float(r['ra'])-float(v['ra']),360.)*math.cos(math.radians(float(r['dec']))),float(r['dec'])-float(v['dec']))
            if sep<140:flagged[r['epic']]='outer_'+t2
    krows=[];trows=[];roster=[]
    for t,r in st.items():
        e=r['epic'];camps=list(map(int,r['camps'].split()))
        hold=camps[len(camps)//2] if len(camps)>1 else None
        for c in camps:
            krows.append(dict(epic=e,tic=t,campaign=c,product={10:102,11:112}.get(c,c),role='reserve' if c==hold else 'discovery'))
        candidates=[]
        for s in sorted(allsec[t]):
            k=t,s;file=seen.get(k,old.get(k,{}).get('file',''))
            if file and (prior/'data/prep'/f'{t}.npz').exists():used[k].add('earlier_2min')
            details=geo.get(k,{col:''for col in ['camera','ccd','x','y']})
            role='pool'
            if k in old:
                if old[k]['discovery']=='True':role='discovery'
                elif old[k]['role']=='test':role='reserve' if not used[k] and t not in uncertain else 'blocked'
                else:role='blocked'
            elif used[k] or t in uncertain:role='discovery'
            if e in flagged:role='blocked'
            candidates.append(dict(epic=e,tic=t,sector=s,method='2min'if file else 'qlp',file=file,**details,legacy=old.get(k,{}).get('role',''),history=' '.join(sorted(used[k])) or ('uncertain'if t in uncertain else''),role=role))
        available=[a for a in candidates if a['role']=='pool']
        if not (hold or cheops[t] or any(a['role']=='reserve' for a in candidates)) and available:
            # Prefer unaccessed short-cadence data, then recent FFIs. Leave at least one full visit untouched.
            max(available,key=lambda a:(a['method']=='2min',a['sector']))['role']='reserve'
        for a in candidates:
            if a['role']=='pool':a['role']='discovery'
            if a['role']=='reserve':assert not a['history'] and a['legacy']!='discovery'
        trows.extend(candidates)
        ntest=sum(a['role']=='reserve'for a in candidates)
        roster.append(dict(**{x:y for x,y in r.items()if x!='nprior'},nprior=len(namesets[e]),k2_test=hold or'',tess_train=sum(a['role']=='discovery' for a in candidates),tess_test=ntest,cheops_test=cheops[t],tess_block=flagged.get(e,''),space_test=bool(ntest or hold or cheops[t])))
    write('k2.csv',krows);write('tess.csv',trows);write('stars.csv',roster)
    counts=dict(stars=len(st),k2=dict(collections.Counter(r['role']for r in krows)),tess=dict(collections.Counter(r['role']for r in trows)),cheops=sum(cheops.values()),eligible_test=sum(r['space_test'] for r in roster),cool_test=sum(r['space_test'] and float(r['pmin'])<=40. for r in roster),blocked=flagged)
    print(counts,flush=True)
    (K/'allocation.json').write_text(json.dumps(dict(utc=now(),counts=counts,tess_stars2px_sha256=digest(t2p.__file__),old_inputs={p:digest(p)for p in ('split.csv','prior_access.csv','target_list.csv','deeper/downloads.csv','late/downloads.csv')}),indent=2)+'\n')
if __name__=='__main__':main()
