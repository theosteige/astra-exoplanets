"""Look for early C5 and C6 event disclosures while keeping follow-up epochs closed."""
import datetime,hashlib,json,pathlib,re,time,sys
import requests
from bs4 import BeautifulSoup
OUT=pathlib.Path(__file__).resolve().parents[1]/'provenance'/'old_events'
CASES=[
    (5,'DPH00019on','211407372','366399453','649234098348072448','08243911+1145137',2365.2214),
    (6,'DPH0001ff3','212663784','2625223','3615763268050196992','13562529-0907315',2413.7991)]
def get(endpoint):
    time.sleep(.6)
    row={'utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'url':endpoint}
    try:
        r=requests.get(endpoint,timeout=20)
        row.update(code=r.status_code,digest=hashlib.sha256(r.content).hexdigest(),length=len(r.content))
        r.raise_for_status()
        return row,r.content
    except Exception as e:
        row['error']=type(e).__name__
        return row,b''
def check(item):
    c,d,k,t,g,m,e=item
    p=OUT/(k+'.json')
    if p.is_file():
        return
    root='https://talk.planethunters.org/boards/BPH0000007/discussions/'+d+'/'
    pages=[];codes=set();ids=set()
    n=1
    while n<=15:
        info,b=get(root if n==1 else root+'?page='+str(n))
        if n>1 and (info.get('digest') in codes or len(b)<2000):
            info,b=get(root+str(n)+'/')
        if info.get('digest') in codes:break
        pages.append(info)
        if len(b)<2000:break
        codes.add(info['digest'])
        soup=BeautifulSoup(b,'html.parser')
        title=soup.title.get_text(strip=True)
        assert 'C'+str(c) in title and 'K2' in title,title
        plain=' '.join(soup.get_text(' ',strip=True).split())
        ids.update(re.findall(r'(?<!\d)21\d{7}(?!\d)',plain))
        where=[a for a in re.finditer(r'(?<!\d)(?:24\d{5}|2\d{3})\.\d+',plain)
                  if min(abs(float(a.group())-e-h) for h in [0,2454833])<=.12]
        info.update(title=title,match_raw=b.count(k.encode()),match_text=plain.count(k),
                    aliases=[a for a in [m,g]if a in plain],nearby_count=len(where),
                    nearby_star_ids=[re.findall(r'(?<!\d)21\d{7}(?!\d)',plain[max(0,z.start()-120):z.end()+100]) for z in where])
        print(k,n,title,info['match_text'],len(where),len(ids),flush=True)
        n+=1
        if n>max([1]+[int(x)for x in re.findall(r'(?:\?page=|/discussions/'+d+r'/)(\d+)',b.decode(errors='ignore'))]):break
    out=dict(epic=k,alias=[t,g,m],epoch=e,campaign=c,pages=pages,independent_epics=len(ids))
    z=[]
    for pid in [3757,7929,22939,12894,6767,11435]:
        for term in [k,t]:
            row,b=get('https://talk.zooniverse.org/searches?section=project-'+str(pid)+'&query='+term+'&page_size=20')
            # No light curves, calendars or subject payloads. Emit only the
            # unique discussion identifiers on an exact target-ID match.
            if b:
                try:
                    hits=json.loads(b)['searches']
                    row['matches']=[s.get('discussion_id')for s in hits if re.search(r'(?<!\d)'+term+r'(?!\d)',str(s.get('title',''))+' '+str(s.get('body','')))]
                except (KeyError,ValueError):
                    row['unusable']=True
            z.append(row)
    out['zooniverse']=z
    print(k,'Zooniverse',len(z),[q['matches'] for q in z if q.get('matches')],sum('matches'not in q for q in z),flush=True)
    with p.open('x') as f:json.dump(out,f,indent=1);f.write('\n')
if __name__=='__main__':
    OUT.mkdir(exist_ok=True,parents=True)
    for a in CASES:check(a)

