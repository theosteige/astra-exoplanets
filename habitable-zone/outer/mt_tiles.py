"""Look up FFI footprints for visits without suitable precomputed photometry."""
from mt_inventory import *
def known():
    rows=readcsv(MT/'coverage.csv')
    out={(r['tic'],int(r['sector'])):('qlp',r['url'])for r in rows if r['status']=='200'and not 99<=int(r['sector'])<=104}
    for r in readcsv(MT/'alternates.csv'):
        if r['status']=='200':out[r['tic'],int(r['sector'])]=r['method'],r['url']
    return out
def px(r):
    return 53.<float(r['x'])<2083. and 9.<float(r['y'])<2039.
def look():
    if SL.exists():raise FileExistsError(SL)
    have=known();g=readcsv(MT/'inventory.csv')
    asked={r['tic']for r in g if r['method']=='qlp'and (r['tic'],int(r['sector']))not in have and px(r)}
    session=requests.Session();rows=[]
    for r in readcsv(MT/'options.csv'):
        if r['tic']not in asked:continue
        a=float(r['ra'])+8.*float(r['pmra'])/3.6e6/math.cos(math.radians(float(r['dec'])))
        b=float(r['dec'])+8.*float(r['pmdec'])/3.6e6
        url='https://mast.stsci.edu/tesscut/api/v0.1/sector'
        resp=session.get(url,params={'ra':f'{a:.8f}','dec':f'{b:.8f}'},timeout=25);resp.raise_for_status()
        j=resp.json();assert 'results'in j
        rows.append(dict(tic=r['tic'],url=resp.url,sha256=sha(resp.content),utc=stamp(),results=j['results']))
        time.sleep(.18)
    put(MT/'footprints.json',(json.dumps(rows,indent=1,sort_keys=True)+'\n').encode())
    print('visits',len(asked),sum(len(d['results'])for d in rows))
def complete():
    have=known();meta={r['tic']:r['results']for r in json.loads((MT/'footprints.json').read_bytes())}
    for r in readcsv(MT/'inventory.csv'):
        t=r['tic'];s=int(r['sector'])
        if (t,s)in have or r['method']!='qlp' or not px(r):continue
        if any((int(x['sector']),int(x['camera']),int(x['ccd']))==(s,int(r['camera']),int(r['ccd']))for x in meta.get(t,[])):
            have[t,s]=('tesscut',f'tess-s{s:04d}-{r["camera"]}-{r["ccd"]}')
    return have
if __name__=='__main__':look();print(Counter(v[0]for v in complete().values()))
