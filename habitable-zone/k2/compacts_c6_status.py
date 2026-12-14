"""New descriptive timing audit of selected C6 clocks. Read summary files and two-field status packets only."""
from pathlib import Path
import csv,gzip,io,sys,struct,ast,zipfile,json,hashlib,math,bisect,statistics
A=Path('findings/compacts')
B=Path('findings/compacts_c6_status')
DIGEST='e30810649bb0dade29f1e00f39da38bd913587a96d3df0615fe18925b2819f7f'
TARGETS=(212596094,212790999)
CAD=.02043348
OPT=131072
EXCLUDE=1130799|8192|2048|OPT
FIRE=1048576|524288
def sha(x):return hashlib.sha256(x).hexdigest()
def keep(p,x):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.is_file():assert p.read_bytes()==x,p
    else:
        with p.open('xb')as f:f.write(x)
def put(name,data):
    s=io.StringIO()
    w=csv.DictWriter(s,fieldnames=list(data[0]),lineterminator='\n')
    w.writeheader();w.writerows(data)
    keep(B/(name+'.csv'),s.getvalue().encode())
def body(p):
    m=(A/'sha256.json').read_bytes()
    assert sha(m)==DIGEST
    x=p.read_bytes();assert sha(x)==json.loads(m)[str(p)]
    return x
def table(name):
    assert name in ('tests','events','profiles')
    return [q for q in csv.DictReader(io.StringIO(gzip.decompress(body(A/(name+'.csv.gz'))).decode()))
            if int(q['epic'])in TARGETS]
def status(e):
    if e not in TARGETS:raise RuntimeError('Unallocated target')
    raw=body(A/'status'/f'{e}_6.npz')
    h=json.loads(body(A/'status'/f'{e}_6.json'))
    assert h['campaign']==6 and h['epic']==e and h['saved']==sha(raw)
    values=[]
    with zipfile.ZipFile(io.BytesIO(raw))as z:
        assert set(z.namelist())=={'TIME.npy','SAP_QUALITY.npy'}
        for k,t,kind in [('TIME','d','<f8'),('SAP_QUALITY','i','<i4')]:
            b=z.read(k+'.npy')
            assert b[:8]==b'\x93NUMPY\x01\x00'
            c=10+struct.unpack('<H',b[8:10])[0]
            meta=ast.literal_eval(b[10:c].decode('ascii'))
            assert meta['descr']==kind and len(meta['shape'])==1
            values.append(struct.unpack('<'+str(meta['shape'][0])+t,b[c:]))
    pairs=[(x,f)for x,f in zip(*values)if math.isfinite(x)]
    assert pairs==sorted(pairs)
    return tuple(zip(*pairs))
def height(offset,duration):
    slope=.135
    def area(x):
        k=min(1.,max(0.,x/duration+.5))
        return (min(k,slope)**2-max(k-(1.-slope),0.)**2)/(2*slope)+max(0.,k-slope)
    return max(0.,(area(offset+.5*CAD)-area(offset-.5*CAD))*duration/CAD)
def centers(t,e,p):
    first=math.ceil((t[0]-e)/p);last=math.floor((t[-1]-e)/p)
    return [(j,e+j*p)for j in range(first,last+1)]
def impact(t,q,tc,d):
    dt=.5*(d+CAD)
    ik=range(bisect.bisect_left(t,tc-dt-2.*CAD),bisect.bisect_right(t,tc+dt+2.*CAD))
    vals=[(t[i]-tc,q[i],height(t[i]-tc,d))for i in ik]
    contact=[(x,f,h)for x,f,h in vals if abs(x)<dt]
    near=min([abs(x)-dt for x,f,h in vals if f&FIRE]+[math.inf])
    z=[(x,f,h)for x,f,h in contact if not(f&EXCLUDE)]
    peak=sum(h*h for x,f,h in contact)
    usable=sum(h*h for x,f,h in z)
    coverage=sum(h for x,f,h in z)*CAD/(d*.865)
    ok=coverage>=.63 and sum(h>.025 for x,f,h in z)>=2 and not any(f&OPT for x,f,h in vals if abs(x)<dt)
    return dict(contact=len(contact),usable=len(z),central=sum(abs(x)<=.5*d for x,f,h in contact),
        central_usable=sum(abs(x)<=.5*d for x,f,h in z),coverage=coverage,energy=usable,
        energy_ratio=(usable/peak if peak else 0.),geometric_only=ok,
        offset_to_firing_contact_cad=near/CAD,thrust=near<=0.,thrust1=near<=CAD,thrust2=near<=2.*CAD,
        contact_flags=' '.join(str(f)for _,f,_ in contact),
        contact_minutes=' '.join(f'{x*1440.:+.4f}'for x,_,_ in contact)),vals
def aggregate(records):
    u=[(float(r['depth']),float(r['info']))for r in records]
    w=sum(b for a,b in u)
    return dict(n=len(u),depth_ppm=sum(a*b for a,b in u)/w if w>0 else None,
         error_ppm=w**-.5 if w>0 else None,score=sum(a*b for a,b in u)/math.sqrt(w)if w>0 else None)
def run():
    tests=table('tests');events=table('events');profiles=table('profiles')
    trial=[];sample=[];audit=[];summary=[]
    for star in TARGETS:
        t,q=status(star)
        for v in tests:
            if int(v['epic'])!=star or int(v['rank'])>2:continue
            ids={m:v[m]for m in ('epic','rank','sign')}
            def chosen(seq):return [r for r in seq if all(r[k]==w for k,w in ids.items())]
            p,e,d=map(float,[v['period'],v['epoch'],v['duration']])
            group=chosen(events);loc=chosen(profiles)
            dates=centers(t,e,p);mapping={}
            for j,tc in dates:
                geom,points=impact(t,q,tc,d)
                info=dict(**ids,cycle=j,center=tc,period=p,duration=d)
                row={**info,**geom}
                for stream in ['protected','fc','ss','quiet','steady']:
                    g=[r for r in group if r['stream']==stream and int(r['cycle'])==j]
                    assert len(g)<=1
                    row['z_'+stream]=float(g[0]['z'])if g else None
                f=[r for r in loc if int(r['cycle'])==j]
                assert len(f)<=1
                row['z_profile']=float(f[0]['z'])if f else None
                row['z_wing']=float(f[0]['wing'])if f else None
                trial.append(row);mapping[j]=row
                for x,b,w in points:
                    sample.append(dict(**info,offset_d=x,offset_min=x*1440.,quality=b,in_contact=abs(x)<.5*(d+CAD),integral=w,
                           basic_clean=not(b&EXCLUDE),thruster=bool(b&1048576),possible=bool(b&524288),not_fine=bool(b&32768),
                           desaturation=bool(b&32)))
            for stream in ('protected','fc','ss'):
                rows0=[r for r in group if r['stream']==stream]
                if rows0:
                    assert abs(aggregate(rows0)['score']-float(v[stream+'_z']))<1.e-6
                for rule in ('none','thrust','thrust1','thrust2'):
                    y=[r for r in rows0 if rule=='none'or not mapping[int(r['cycle'])][rule]]
                    audit.append(dict(**ids,stream=stream,erosion=rule,cycles=' '.join(r['cycle']for r in y),**aggregate(y)))
            counts=[]
            for i in range(512):
                hits=centers(t,e+p*(i+.5)/512.,p)
                if len(hits)!=len(dates):continue
                q0=[impact(t,q,tc,d)[0]for j,tc in hits]
                counts.append((sum(not h['geometric_only']for h in q0),sum(h['thrust']for h in q0)))
            n=sum(not h['geometric_only']for h in mapping.values());m=sum(h['thrust']for h in mapping.values())
            summary.append(dict(**ids,period=p,epoch=e,n_events=len(dates),n_status_lost=n,n_reset_overlap=m,reference_n=len(counts),
                   fraction_as_many_lost=statistics.mean(int(x>=n)for x,y in counts),
                   fraction_as_many_contacts=statistics.mean(int(y>=m)for x,y in counts)))
    for n,d in [('events',trial),('cadences',sample),('eroded',audit),('geometry',summary)]:put(n,d)
    for u in trial:
        if u['rank']==u['sign']=='1':
            print(u['epic'],u['cycle'],round(u['center'],5),u['central_usable'],u['central'],round(u['coverage'],3),
                 round(u['energy_ratio'],3),u['contact_flags'],u['geometric_only'])
    for r in audit:
        if r['rank']==r['sign']=='1'and r['stream']=='protected':print(r['epic'],r['erosion'],r['n'],round(r['score']or 0.,3))
    for r in summary:
        if r['rank']==r['sign']=='1':print(r)
if __name__=='__main__':run()
