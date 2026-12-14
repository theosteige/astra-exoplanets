"""Construct a metadata-only MEarth North/South DR11 roster. No photometry reads."""
from me_meta import *
from ir_inventory import CATS,read,num,digest
from kb_inventory import periods
from collections import Counter,defaultdict
import numpy as np,math,csv,io,os,html
from scipy.spatial import cKDTree
def sex(a):
    h,m,s=[float(x)for x in a.lstrip('+-').split()]
    return (-1 if a[0]=='-'else 1.)*(h+m/60.+s/3600.)
def rows(n,code):
    path=f'DR11/{code}/';b=get(n,path);out=[];bad=0
    for ln in b.decode('latin-1').splitlines():
        x=re.search(r'href="(lc/[^"]+\.txt)"',ln)
        if not x or not "[lc]" in ln:continue
        l=html.unescape(re.sub('<.*?>','',ln))
        try:
            q=[l[a:b].strip() for a,b in [(0,15),(16,23),(24,29),(30,35),(36,42),(43,59),(60,72),(73,85),(85,93),(93,101),(101,108),(108,115),(115,136),(136,143),(143,163),(163,168),(168,173),(173,178),(178,185),(185,192),(192,199),(199,204),(204,209),(209,210),(211,217),(217,233),(233,240),(240,245),(246,254),(255,263)]]
            name,gj,lhs,rnltt,hip,tm,ra,dec,pmra,pmdec,plx,eplx,ref,spt,src,bmag,rmag,imag,j,h,k,mass,rad,kind,tel,texp,nmeas,nni,start,end=q
            ra=sex(ra)*15;dec=sex(dec);pmra=num(pmra,'0')*1.e3;pmdec=num(pmdec,'0')*1.e3
            if abs(dec)>90 or ra<0 or ra>=360 or not tel.startswith('tel')or len(start)!=8 or len(end)!=8:raise ValueError((ra,dec,tel,start,end))
            out.append(dict(hem=n,name=name,gj=gj,lhs=lhs,tm=tm,ra=ra,dec=dec,pmra=pmra,pmdec=pmdec,plx=num(plx)*1.e3,spt=spt,j=num(j),h=num(h),k=num(k),mass=num(mass),rad=num(rad),kind=kind,tel=tel,texp=texp,nmeas=int(nmeas),nights=int(nni),start=start,end=end,url=urllib.parse.urljoin(ROOT,path+x[1])))
        except Exception as exc:
            bad+=1
            if bad<3:print('bad',repr(l[:264]),str(exc)[:180],flush=True)
    print('MEarth index',code,len(out),'skipped',bad,flush=True)
    return out
def xyz(a,b):
    x,y=np.deg2rad(np.asarray(a)),np.deg2rad(np.asarray(b));return np.column_stack([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)])
def write(file,a):
    if not a:return
    f=io.StringIO();w=csv.DictWriter(f,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
    (M/file).write_bytes(gzip.compress(f.getvalue().encode(),mtime=0))
def files():
    return rows('n','north2011-2022')+rows('s','south2014-2022')
def group(r):
    if r['tm']!='NULL':return r['tm']
    if r['name']!='NULL':return r['name']
    return f"{r['ra']:.4f},{r['dec']:.4f}"
def match(active,fn,sec):
    X=xyz([r['ra']for r in active],[r['dec']for r in active]);tree=cKDTree(X)
    x=[]
    with (gzip.open(fn,'rt')if str(fn).endswith('.gz')else open(fn))as f:
        for r in csv.DictReader(f):
            a=num(r.get('ra16'),r.get('ra'),r.get('_RA'));b=num(r.get('dec16'),r.get('dec'),r.get('_DE'))
            if math.isfinite(a+b):
                x.append((a,b,r.get('epic')or r.get('tic')or r.get('source_id')or r.get('KIC')or r.get('hostname'),r.get('hostname')or r.get('name')or r.get('host')or r.get('toi')or'',r.get('tran_flag',''),r.get('st_teff','')))
    if not x:return []
    Y=xyz(*zip(*[v[:2]for v in x]));pairs=[];eps=1./206264.806
    for j,idx in enumerate(tree.query_ball_point(Y,(sec+300.)*eps)):
        for i in idx:
            r=active[i];d=np.linalg.norm(X[i]-Y[j])/eps
            if d<=sec+.03*math.hypot(r['pmra'],r['pmdec']):
                pairs.append(dict(tm=group(r),source=str(fn).split('/')[-1],other=x[j][2],name=x[j][3],sep=d,tran=x[j][4],teff=x[j][5]))
    return pairs
def inventory():
    allr=files();g=defaultdict(list)
    for r in allr:g[group(r)].append(r)
    active=[]
    for key,a in g.items():
        h=max(a,key=lambda r:r['nmeas']);q=sum(v['nmeas']for v in a)
        if q<500 or h['rad']>.6:continue
        active.append(dict(**h,targets=len(a),total=q,nnmax=max(v['nights']for v in a)))
    active.sort(key=lambda x:-x['total']);print('sources',len(g),'eligible',len(active),'n>=2k',sum(r['total']>=2000 for r in active),flush=True)
    if not active:return
    why=defaultdict(set);over=[]
    paths=CATS+['target_list.csv','infr/gj/cross.json']
    for fn in paths[:-1]:
        hits=match(active,fn,300.)
        for h in hits:h['source']=fn;why[h['tm']].add(fn)
        over+=hits
    z=Path(os.environ['HIST'])/'results/ps_compact.csv';prev=match(active,z,40.);ids=defaultdict(list)
    for h in prev:
        if h['name']and h['name']not in ids[h['tm']]:ids[h['tm']].append(h['name'])
    for r in active:
        r['blocked']=' '.join(sorted(why[group(r)]));r['hosts']=' | '.join(ids[group(r)])
    write('all.csv.gz',allr);write('active.csv.gz',active);write('overlap.csv.gz',over);write('known.csv.gz',prev)
    clear=[r for r in active if not r['blocked']]
    print('clear',len(clear),'n>=2k',sum(r['total']>=2000 for r in clear),'hosts',sum(bool(r['hosts'])for r in clear),flush=True)
    for r in [r for r in clear if r['hosts']][:16]+clear[:4]:print(group(r),r['hosts'],r['gj'],r['total'],r['nnmax'],r['mass'],r['rad'],r['spt'],flush=True)
if __name__=='__main__':inventory()
