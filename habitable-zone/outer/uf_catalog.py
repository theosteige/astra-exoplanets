"""Resolve the first 32 geometric candidates using TIC v8 metadata only."""
from uf_noise import *
from urllib.parse import parse_qs,urlparse
SUFFIX='Mast.Catalogs.Tic.Cone'
STORE=Q/'tic'
def identity(r):
    sid=r['source_id'];tm=r['tm']
    f=STORE/(sid+'.json')
    if f.exists():return json.loads(f.read_bytes())
    p=Path('../ttv/ridge/aliases')/f.name
    query=dict(service=SUFFIX,params=dict(ra=round(num(r['ra16']),8),dec=round(num(r['dec16']),8),radius=.012),format='json',pagesize=150,page=1)
    if p.is_file():
        d=json.loads(p.read_bytes());z=json.loads(parse_qs(urlparse(d['query']).query)['request'][0])
        # Stored RA values rounded independently by up to 0.000036 arcsec.
        if max(abs(z['params'][k]-query['params'][k])for k in ('ra','dec'))<2.e-8:
            for k in ('ra','dec'):query['params'][k]=z['params'][k]
        if z!=query or d['id']!=sid or d['tm']!=tm or d['status']!=200:raise ValueError('stored identity')
        out=dict(source='prior MAST TIC metadata',sha256=dig(p),request=query,stored=d['utc'],response=d['sha256'],field=d['field'])
    else:
        u='https://mast.stsci.edu/api/v0/invoke';payload={'request':json.dumps(query,separators=(',',':'))}
        info,b=get(u,payload,30);time.sleep(1.0)
        if info.get('status')!=200 or len(b)>2000000:return dict(error='catalogue unavailable')
        d=json.loads(b)
        if d.get('status')!='COMPLETE':return dict(error='catalogue incomplete')
        a=[{k:t.get(k)for k in ('ID','GAIA','TWOMASS','ra','dec','Tmag','Teff','mass','rad','disposition','objType','plx','pmRA','pmDEC','e_rad','e_mass','e_Teff')}for t in d['data']]
        out=dict(source='public MAST TIC',request=query,origin=info,field=a)
    jwrite(f,out);return out
def select(r,q):
    stars=q.get('field',[]);matches=[t for t in stars if str(t['TWOMASS']).removeprefix('J')==r['tm']]
    if not stars or len(stars)>=150 or len(matches)!=1:return dict(veto='ambiguous identity')
    t=matches[0]
    def separation(g):
        c=np.cos(np.radians(num(r['dec16'])))
        ra=num(g['ra'])+16*num(g['pmRA'],0)/3.6e6/c
        dec=num(g['dec'])+16*num(g['pmDEC'],0)/3.6e6
        return np.hypot(c*(ra-num(r['ra16'])),dec-num(r['dec16']))*3600.
    a=separation(t)
    src=[(separation(g),10**(.4*(num(t['Tmag'])-num(g['Tmag']))))for g in stars if g['ID']!=t['ID']]
    contamination=sum(z for d,z in src if d<32.)
    reasons=[]
    if str(t['GAIA'])!=r['source_id']or not 0<=a<2.:reasons.append('cross-identification')
    if t['objType']!='STAR'or t['disposition']not in (None,'','SPLIT'):reasons.append('status')
    if not abs(num(t['Tmag'])-num(r['tmag']))<.6:reasons.append('flux')
    if not contamination<.2 or any(d<32. and not z<.25 for d,z in src):reasons.append('neighbor')
    return dict(tic=t['ID'],gaiaDR2=t['GAIA'],tsep=a,ntic=len(stars),nother=min([d for d,_ in src],default=43.2),tmag_tic=t['Tmag'],rad_tic=t['rad'],teff_tic=t['Teff'],blend=contamination,veto=','.join(reasons))
def batch():
    if (Q/'allocation.json').exists():raise ValueError('sealed')
    STORE.mkdir(exist_ok=True)
    items=[];source=read(Q/'provisional.csv')[:32]
    for j,r in enumerate(source,1):
        z=identity(r);v=select(r,z)
        item=dict(rank=j,source_id=r['source_id'],tm=r['tm'],tic='',gaiaDR2='',tsep='',ntic=0,nother='',tmag_tic='',rad_tic='',teff_tic='',blend='',veto='')
        item.update(v);items.append(item)
        print(j,item['tic'],round(num(item['blend']),3),item['veto'],flush=True)
    write(Q/'candidates.csv',items)
if __name__=='__main__':batch()
