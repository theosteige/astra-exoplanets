"""Public VizieR static stellar properties. Positions sent only for unreserved targets."""
from co_query import *
from nv_meta import BASE
from kp_guard import sky
FIELDS='TIC,RAJ2000,DEJ2000,GAIA,HIP,Tmag,Vmag,Dist,Teff,Rad,Mass,logg,pmRA,pmDE,s_Teff,s_Rad,s_Mass'
def pre():
    return sorted([x for x in read(C/'pool.csv.gz')if not x['excluded']and num(x['nights'])>=40],key=lambda x:-num(x['nights']))
def req(a):
    coords=[f"{num(x['ra']):.7f}{num(x['dec']):+.7f}"for x in a]
    lines=['-source=IV/39/tic82','-out.max=7000','-out='+FIELDS,'-out.add=_q,_r','-c.rs=170','Tmag=<11.5','-c=<<====AstroqueryList',*coords,'====AstroqueryList']
    return '\n'.join(lines)
def query(a):
    payload=req(a)
    meta=dict(utc=now(),endpoint=BASE,request_sha=sha(payload.encode()),n=len(a),names=[x['target_name']for x in a])
    try:
        r=requests.post(BASE,data=payload,timeout=(10,75),allow_redirects=False)
    except requests.RequestException as e:return dict(meta,error=type(e).__name__),[]
    meta.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
    if r.status_code==429:raise RuntimeError('cooldown')
    if r.status_code!=200:return meta,[]
    t=[s for s in r.content.decode('utf8','ignore').splitlines()if s and not s.startswith('#')]
    if len(t)<4:return meta,[]
    print(t[0][:180],len(t)-3,flush=True)
    if not set(FIELDS.split(',')+['_q']).issubset(t[0].split('\t')):return dict(meta,unrecognized=t[0][:190]),[]
    o=[]
    for z in csv.DictReader([t[0],*t[3:]],delimiter='\t'):
        x={k:(v or '').strip()for k,v in z.items()}
        if not x['_q'].isdigit():continue
        j=int(x['_q'])-1
        if not 0<=j<len(a):raise ValueError('crossmatch index')
        sep=np.linalg.norm(sky(a[j])-sky(dict(ra=x['RAJ2000'],dec=x['DEJ2000'])))*206265.
        if sep>171:raise ValueError('crossmatch identity')
        o.append(dict(target_name=a[j]['target_name'],sep=round(float(sep),3),**x))
    return meta,o
def run():
    p=C/'tic';p.mkdir(exist_ok=True);rows=pre()
    for i in range(0,len(rows),40):
        f=p/(str(i)+'.csv');g=f.with_suffix('.json')
        if g.exists():
            if not f.exists():return
            continue
        d,x=query(rows[i:i+40])
        print(i,len(x),d.get('status'),d.get('error'),flush=True)
        if x:write(f,x);d.update(extracted=dig(f))
        jwrite(g,d)
        if not x:break
        time.sleep(2.)
if __name__=='__main__':run()
