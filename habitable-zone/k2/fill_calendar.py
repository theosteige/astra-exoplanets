"""Extract engineering calendars only from NASA documentation, never from light curves."""
import requests,hashlib,re,json
from pathlib import Path
import pymupdf as fitz
from bs4 import BeautifulSoup
from block19_catalog import sha,pin
ROOT=Path('tmp/fill')
URL='https://heasarc.gsfc.nasa.gov/docs/tess/data_release_notes.html'
SECTORS=[7,34,44,45,46,61,71,72,88,91]


def fetch():
    summary=ROOT/'notes.html'
    if not summary.exists():
        s=requests.get(URL,timeout=40)
        s.raise_for_status()
        pin(summary,s.content)
    e=summary.read_bytes()
    b=BeautifulSoup(e,'html.parser')
    entries={}
    for n in [88,91]+[k for k in SECTORS if k not in (88,91)]:
        f=ROOT/('schedule_'+str(n)+'.json')
        if f.exists():
            entries[n]=json.loads(f.read_text())
            continue
        url=b.find('div',id='sector-'+str(n)).find('a')['href']
        assert re.fullmatch('https://archive.stsci.edu/missions/tess/doc/tess_drn/tess_sector_0?'+str(n)+'_drn[0-9]+_v[0-9]+.pdf',url)
        resp=requests.get(url,timeout=(10,45));resp.raise_for_status()
        pdf=fitz.open(stream=resp.content,filetype='pdf')
        table=[]
        for i in (4,5,6,0,1,2,3):
            page=' '.join(pdf[i].get_text().split())
            if 'Orbit 'not in page or ('Start'not in page and 'start'not in page):continue
            rows=re.findall(r'(?:Orbit [0-9]+[ab]?|Contingency mode)(?: [sS]tart| [eE]nd)? [0-9 -]+:[0-9]+:[0-9.]+ ([0-9]{4}[.][0-9]{3,}) ([0-9]{6,7})',page)
            if len(rows)>=4:
                table=[dict(tjd=float(t),index=int(j))for t,j in rows]
                break
        if not table:
            print('format',n,[(i,z[:460]) for i in range(7)for z in [' '.join(pdf[i].get_text().split())]if '2019-01-'in z or '190203'in z],flush=True)
            continue
        assert len(table)%2==0
        entries[n]=dict(url=url,sha=sha(resp.content),page=i+1,times=table)
        print(n,table[0],table[-1],len(table),flush=True)
        pin(f,(json.dumps(entries[n],indent=2)+'\n').encode())
    if len(entries)==len(SECTORS):
        record=dict(index_url=URL,index_sha=sha(e),units='TJD = Julian date minus 2457000, paired engineering boundaries. 91 includes contingency break.',sectors=entries)
        pin(ROOT/'schedule.json',(json.dumps(record,indent=2)+'\n').encode())


if __name__=='__main__':fetch()
