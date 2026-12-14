"""Historical candidate availability after all night, same-object and component vetoes."""
from qa_dates import *
import urllib.parse
AUTH='10f8ad9c323c6780f90a828baa5c1ca57e8e4f13b0238deb71599c1c9b16cbf3'
Q=Path('quiet')
def calendar():
    q05data,train=q05()
    p=json.loads((Q/'dates/q05.json').read_bytes())
    parms=urllib.parse.parse_qs(urllib.parse.urlsplit(p['url']).query)
    if parms['-out']!=['recno,BJD']or parms['-source']!=['J/A+A/693/A164/tablea1']:raise ValueError('original QR projection')
    v1=read(Q/'parts.csv');v2=read('north/parts.csv')
    files={r['id']:r for src in [Q/'tables.csv',Path('north/tables.csv')]for r in read(src)}
    if [i for i,k in files.items()if 'SOPHIE'in k['facility']]!=['q05']:raise ValueError('additional SOPHIE')
    T=np.array([num(x['time_jd'])for x in q05data if x['role']=='reserve'])
    D=np.array([num(x['time_jd'])for x in q05data if x['role']=='discovery'])
    earlier=np.array([num(z['bjd_proxy'])for z in read(Q/'historical.csv.gz')if z['host']=='Gl 725 A'])
    pe=np.asarray([num(x['time_jd'])for x in v1+v2 if 'CARM'in x['instrument']and x['role']=='reserve'])
    old=read(OLD)
    ep2=set()
    for row in old:
        if row['bjd']and 'ep2'in row['source'].lower():
            t=num(row['bjd'])-2400000.5
            ep2.update([math.floor(t-.012),math.floor(t+.012)])
    R=set(int(z['night'])for z in read(SP/'allocation.csv.gz')if z['decision']=='R')
    pending=set()
    for i in range(6):
        file=DST/('m%02d.csv.gz'%i);meta=json.loads(file.with_suffix('').with_suffix('.json').read_bytes())
        if dig(file)!=meta['output']:raise ValueError('earlier IR guard')
        pending.update(int(num(x['mjd_start']))for x in read(file))
    jv=set(int(x['night'])for x in read('joint1151/potential.csv'))
    jv_dr=np.asarray(json.loads(Path('joint1151/allocation.json').read_bytes())['selectors']['DR1']['BJD'])
    assignment=[]
    for r in q05data:
        b=num(r['time_jd']);role=r['role']
        gap=np.min(abs(b-D));prev=np.min(abs(b-earlier))
        new='D'if role=='discovery'else 'possible_test'if role=='reserve'and min(gap,prev)>1.01 else 'excluded'
        assignment.append(dict(id='q05',instrument='SOPHIE',recno=r['recno'],bjd=b,prior=role,nearest_D=gap,nearest_old=prev,role=new))
    if Counter(x['role']for x in assignment)!={'D':84,'possible_test':59,'excluded':21}:raise ValueError('old SOPHIE exposure')
    return T,D,pe,jv_dr,assignment,dict(EP2=ep2,SP_hold=R,SP_missing=pending,JV=jv)
def metadata():
    q=allowed(AUTH);cadc=[]
    for z in q['cadc']:
        f=CAL/(z['id']+'.csv.gz');receipt=json.loads((CAL/(z['id']+'.json')).read_bytes())
        if dig(f)!=receipt['digest'] or receipt['seal']!=AUTH:raise ValueError('CADC timing')
        a=read(f);check(a,z);cadc.extend(a)
    f=CAL/'optical.csv';receipt=json.loads((CAL/'optical.json').read_bytes())
    if dig(f)!=receipt['digest']or receipt['seal']!=AUTH:raise ValueError('DR1 timing')
    return cadc,read(f)
def positions(rows):
    src=read(QA/'stars.csv');names=[v['target_name']for v in src]
    old=previous();coords=[]
    for x in rows:
        n=x['target_name'];k=product(x['uri'])
        t=.5*(num(x['mjd_start'])+num(x['mjd_end']));yr=2000.+(t-51544.5)/365.25
        j=names.index(n)
        b=old[n][k]
        ra=num(x['ra']);dec=num(x['dec'])
        sep=lambda j,e:float(angle(src[j],ra,dec,e))
        pm=src[j];de=num(pm['dec16']);dy=yr-2016.
        east=(ra-num(pm['ra16']))*np.cos(np.radians(de))*3600.-num(pm['pmra'])*dy/1000.
        north=(dec-de)*3600.-num(pm['pmdec'])*dy/1000.
        coords.append(dict(key=k,star=n,mjd=t,night=int(t),BJD=b,ra=ra,dec=dec,epoch=yr,same=sep(j,yr),other=sep(1-j,yr),
                           same2000=sep(j,2000.),other2000=sep(1-j,2000.),same2016=sep(j,2016.),other2016=sep(1-j,2016.),east=east,north=north))
    return coords
def survey():
    v=calendar();rows,opt=metadata()
    print('old',len(rows),Counter(x['object']for x in opt))
    a=positions(rows)
    for k in ['Gl725A','Gl725B']:
        b=[x for x in a if x['star']==k]
        print(k,len(b),'nights',len(set(x['night']for x in b)))
        for key in ['same','other','same2000','other2000','east','north']:
            print(key,np.round(np.quantile([x[key]for x in b],[0,.1,.5,.90,1]),3))
    for al in [N,S]:
        t=np.array([num(r['bjd'])for r in opt if r['object']==al])
        print(al,'to q05',np.min(abs(v[0][:,None]-t)),'to other R',np.min(abs(v[2][:,None]-t)),'same JV',sum(abs(t[:,None]-v[3]).min(axis=1)<.6))
if __name__=='__main__':survey()
