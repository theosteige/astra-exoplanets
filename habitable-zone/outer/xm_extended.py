"""Additional late sky guards and exposure-level overlap receipts."""
from xm_release import *
PRESETS={'K2serendip':('../k2/tmp/serendip/guards64.csv','3ea8f5cdc841b6f2033928270fde8b31b73c9a2ce00170cc905388bd7520b19a'),
         'Keplercompanion':('../ttv/companion/potential.csv',None)}
def track(t):
    a=num(t.get('ra16',t.get('ra')));d=num(t.get('dec16',t.get('dec')))
    pmra=num(t.get('pmra'),0.);pmdec=num(t.get('pmdec'),0.)
    dt=np.array([1990.,1995.,2000.,2005.,2010.,2015.,2016.,2020.,2025.,2030.,2035.])-2016.
    alpha=np.deg2rad(a+pmra/3600000.*dt/np.cos(np.deg2rad(d)))
    delta=np.deg2rad(d+pmdec/3600000.*dt)
    u=np.column_stack([np.cos(alpha)*np.cos(delta),np.sin(alpha)*np.cos(delta),np.sin(delta)])
    if not np.isfinite(u).all():raise ValueError('position')
    return u
def fields():
    rows=[]
    for label,(file,prior)in PRESETS.items():
        p=Path(file);digest=dig(p)
        if prior and prior!=digest:raise ValueError('guard hash')
        target=read(file)
        if not target:raise ValueError('missing field')
        keys='epic tid Gaia ra16 dec16 pmra pmdec'.split()if label=='K2serendip'else'KIC ra dec'.split()
        for z in target:
            rows.append(dict(group=label,sha256=digest,source=next(z[key]for key in ['epic','KIC']if key in z),tid=z.get('tid',''),Gaia=z.get('Gaia',''),
                             ra16=z[keys[-4]]if label=='K2serendip'else z['ra'],dec16=z[keys[-3]]if label=='K2serendip'else z['dec'],pmra=z.get('pmra','0'),pmdec=z.get('pmdec','0')))
    return rows
def proximity(records):
    out=[]
    for t in read(XM/'priority.csv'):
        u=track(t)
        for label in PRESETS:
            mask=[x for x in records if x['group']==label]
            if any(t['tic']==x['tid'] or t['source_id']==x['Gaia']for x in mask):raise ValueError('ID collision')
            dist=[np.min(np.linalg.norm(u[:,None,:]-track(x)[None,:,:],axis=2))for x in mask]
            m=np.argmin(dist);sep=2*np.arcsin(.5*dist[m])*206264.806
            if sep<400.:raise ValueError('sky collision')
            out.append(dict(host=t['hostname'],group=label,n=len(mask),nearest=mask[m]['source'],arcsec=float(sep)))
    return out
def exposure(a):
    slips=[];visits=[]
    for k in LIVE:
        d=[num(x['bjd'])for x in a if x['role']=='D'and x['host']==k]
        r=[x for x in a if x['role']=='R'and x['host']==k]
        for x in r:
            b=num(x['bjd']);gap=closegap(b,d)
            other=closegap(b,[num(u['bjd'])for u in a if u['role']=='D'and u['inst']==x['inst']])
            if min(gap,other,x['other_D'],x['old_gap'],x['other_R'])<=GUARD:raise ValueError('gap')
            slips.append(dict(host=k,tag=x['tag'],id=x['id'],night=x['night'],label=x['label'],to_own_D=gap,to_inst_D=other,old_gap=x['old_gap'],old_D=x['other_D'],old_R=x['other_R']))
    for tag,left,right,tol in [('g12m','red','blue',.001),('g12o','HARPSN_DRS','HARPSN_sBART',1.e-7),('g12o','ESPRESSO_DRS','ESPRESSO_sBART',1.e-7)]:
        y=[v for v in a if v['tag']==tag and v['label']==left]
        x=[v for v in a if v['tag']==tag and v['label']==right]
        assigned=set()
        for v in x:
            other=min(y,key=lambda r:abs(num(r['bjd'])-num(v['bjd'])))
            delta=abs(num(other['bjd'])-num(v['bjd']))
            if delta>tol or v['role']!=other['role']or other['id']in assigned:raise ValueError((tag,delta,'pair'))
            assigned.add(other['id'])
            visits.append(dict(source=tag,first=left,second=right,id1=other['id'],id2=v['id'],delta=delta,night=v['night'],role=v['role']))
    return slips,visits
def run():
    a=roles()
    sky=fields()if not LOCK.exists()else read(XM/'skylate.csv')
    check=proximity(sky);slips,visits=exposure(a)
    if not LOCK.exists():
        write(XM/'skylate.csv',sky);write(XM/'skycheck.csv',check);write(XM/'final_roles.csv.gz',a)
        write(XM/'gapcheck.csv',slips);write(XM/'pairs.csv',visits)
    print('PASS',len(a),len(slips),len(visits),min(x['arcsec']for x in check),min(v['to_own_D']for v in slips if v['host']==G12))
if __name__=='__main__':run()
