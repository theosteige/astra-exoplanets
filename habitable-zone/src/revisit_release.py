"""Check archive listing dates and public product listings without touching any flux."""
from pathlib import Path
import hashlib,datetime,json,requests,sys
from urllib.parse import urlencode
import xml.etree.ElementTree as ET
import time,re,collections
def check(out):
    p=Path(out)
    if p.exists():raise FileExistsError(p)
    p.parent.mkdir(exist_ok=True,parents=True)
    rows=[]
    for s in (109,110,111):
        key=f's{s:04d}'
        parts=['tess/public/tid/','tess/public/ffi/','tess/public/hlsp/qlp/','tess/public/hlsp/tess-spoc/','tess/public/hlsp/tglc/']
        for a in ['lc','ffic']+parts:
            if '/'in a:
                tag=a
                link='https://stpubdata.s3.amazonaws.com/?'+urlencode({'list-type':2,'prefix':tag+key+'/','max-keys':3})
            else:link=f'https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_{a}.sh'
            d={'date':datetime.datetime.now(datetime.timezone.utc).isoformat(),'sector':s,'type':a,'url':link}
            try:
                r=requests.get(link,timeout=(8,30),headers={'User-Agent':'TemperateTransitResearch/1.0 archive inventory'})
                b=r.content
                d.update(status=r.status_code,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),modified=r.headers.get('Last-Modified'))
                if r.ok:
                    if '/'in a:
                        z=ET.fromstring(b)
                        d.update(examples=[u.text for u in z.findall('.//{*}Key')],truncated=z.findtext('.//{*}IsTruncated'))
                    else:
                        q=[z for z in b.decode().splitlines() if 'fits'in z]
                        d.update(nfits=len(q),examples=q[:1]+q[-1:])
                        if a=='ffic':
                            names=[re.search(r'tess(\d{13})-s(\d+)-([1-4])-([1-4])-\d+-s_ffic\.fits',u)for u in q]
                            v=collections.defaultdict(set)
                            for z in names:
                                if z:
                                    assert int(z[2])==s
                                    v[z[3]+z[4]].add(z[1])
                            d.update(cameras={k:[len(u),min(u),max(u)] for k,u in sorted(v.items())},matched=sum(bool(r)for r in names))
                            assert len(v)==16
            except Exception as e:d.update(problem=str(e)[:125])
            rows.append(d)
            print(s,a,d.get('status','error'),d.get('nfits',len(d.get('examples',[]))),flush=True)
            time.sleep(.32)
    p.write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':check(sys.argv[1])
