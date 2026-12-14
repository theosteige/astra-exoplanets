"""NASA/K2 GO metadata only. Record repeated WD-program targets, no measurements."""
import requests,re,hashlib,csv,io,json,shutil,datetime
from pathlib import Path
from collections import defaultdict
from bs4 import BeautifulSoup
HERE=Path('tmp/wd')
HOST='https://keplergo.github.io/KeplerScienceWebsite/'
receipts=[]
def get(path):
    assert shutil.disk_usage('.').free>12.25*2**30
    r=requests.get(HOST+path,timeout=(6.,42.))
    r.raise_for_status();b=r.content
    receipts.append(dict(url=r.url,sha256=hashlib.sha256(b).hexdigest(),size=len(b),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
    return b
page=BeautifulSoup(get('k2-approved-programs.html'),'html.parser')
programs={}
for row in page.find_all('tr'):
    txt=' '.join(row.stripped_strings)
    if 'white dwarf'in txt.lower()or 'white-dwarf'in txt.lower():
        gid=txt.split()[0]
        if gid.startswith('GO'):programs[gid]=txt
print(len(programs),'WD proposal labels',flush=True)
b=get('data/GO_all_campaigns_to_date.csv')
def rows():
    for v in csv.reader(io.StringIO(b.decode('utf-8-sig'))):
        if len(v)!=6 or not v[0].isdigit():continue
        if not re.fullmatch('2[0-9]{8}',v[0]):continue
        yield [k.strip()for k in v]
stars=set()
for e,a,d,m,p,c in rows():
    if set(re.findall(r'GO[0-9]+',p)) & set(programs):stars.add(e)
x=defaultdict(list)
for e,a,d,m,p,c in rows():
    if e in stars:x[e].append((a,d,m,p,c))
rep=[]
for e in sorted(stars):
    points=x[e]
    if len({q[-1] for q in points})<2:continue
    a,d,m,_,_=points[0]
    k=[q[-1]for q in points if re.search('SC',q[-2])]
    rep.append(dict(epic=e,ra=a,dec=d,mag=m,visits=' '.join(q[-1]for q in points),sc=' '.join(k),count=len(k),programs='|'.join(q[-2]for q in points)))
print('stars',len(stars),'repeated',len(rep),'short',sum(q['count']>=1 for q in rep),'2short',sum(q['count']>=2 for q in rep),flush=True)
print('example program codes, no observations',[(q['visits'],q['sc'],q['programs'])for q in rep[:3]],flush=True)
for k,v in [('sources',dict(inputs=receipts,programs=programs,stars=len(stars),repeated=len(rep)))]:
    (HERE/(k+'.json')).write_text(json.dumps(v,indent=2)+'\n')
with open(HERE/'repeated.csv','w')as f:
    w=csv.DictWriter(f,fieldnames=rep[0].keys());w.writeheader();w.writerows(rep)
