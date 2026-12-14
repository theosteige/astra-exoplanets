"""Public archive and literature triage on promising training directions. Metadata only."""
from geography import *
from textcheck import run as local_text
from pathlib import Path
import requests,io,time,gzip,re,hashlib
from bs4 import BeautifulSoup
ROOT=Path('priority')
def fetch(base,name,url,params=None):
    p=base/name;m=p.with_suffix(p.suffix+'.meta')
    if m.exists()and p.exists():
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        assert hashlib.sha256(b).hexdigest()==read(m)['sha256']
        return b
    try:
        stamp=utc();r=requests.get(url,params=params,headers={'User-Agent':'TemperateTransitResearch/1.0 public catalogue verification'},timeout=(8,32))
        r.raise_for_status();b=r.content
        assert (10<len(b)<22000000)or(b.strip()==b'source_id' and p.suffix=='.csv')
        p.write_bytes(gzip.compress(b,3,mtime=0)if p.suffix=='.gz'else b)
        m.write_text(json.dumps(dict(url=r.url,requested=stamp,received=utc(),n=len(b),status=r.status_code,sha256=hashlib.sha256(b).hexdigest()),indent=1)+'\n')
        return b
    except Exception as e:
        f=base/'errors.log'
        with open(f,'a')as fp:fp.write(str(utc())+' '+name+' '+repr(e)[:480]+'\n')
        print('INCONCLUSIVE',base,name,repr(e)[:135],flush=True)
def coords(g):
    q=next(row for row in csv.DictReader(open('roster.csv'))if int(row['survey_id'])==g)
    m=read(f'discovery/{q["source_id"]}.json')
    assert not m['skip'] and len(m['ids'])==1
    return q,m['ids'][0]
def inspect(idx):
    q,tic=coords(idx);g=q['source_id'];ra=float(q['ra']);dec=float(q['dec'])
    base=ROOT/str(tic);base.mkdir(exist_ok=True,parents=True)
    aliases=[str(tic),str(g),q['name_2mass'],f'TIC {tic}','J'+q['name_2mass']]
    summary=dict(started=utc(),survey_id=idx,tic=tic,g=g,aliases=aliases)
    u=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}'
    a=fetch(base,'exofop.json',u+'&json')
    if a:
        try:
            j=json.loads(a);assert str(j['basic_info']['tic_id'])==str(tic)
            basic=j['basic_info'];summary['basic_info']=basic
            summary['fop_entries']={k:len(v or [])for k,v in j.items()if k in ['tois','ctois','planet_parameters','files','notes','spectroscopy']or 'note'in k or 'tag'in k}
            for name in basic['star_names'].split(','):
                name=name.strip()
                if name and name not in aliases:
                    if name.startswith('Gaia DR'):
                        if name.split()[-1]not in aliases:aliases.append(name.split()[-1])
                    elif not name.startswith('2MASS '):aliases.append(name)
            summary['stellar']=[{k:r.get(k)for k in ['teff','srad','mass','logg']}for r in j.get('stellar_parameters',[])if 'teff'in r]
        except Exception as error:summary['fop_error']=repr(error)
    print('SOURCE',idx,tic,aliases,'public tags',summary.get('fop_entries'),'basic',summary.get('basic_info'),flush=True)
    h=fetch(base,'exofop.html.gz',u)
    if h:
        x=h.decode(errors='replace');ok=len(x)>20000 and str(tic)in x and 'CTOI'in x
        if not ok:
            h=fetch(base,'retry.html.gz',u+'&name=TOI');x=h.decode(errors='replace')if h else ''
            ok=len(x)>20000 and str(tic)in x and 'CTOI'in x
        lines=[' '.join(re.sub('<[^>]*>',' ',n).split())for n in x.splitlines()if re.search('candidate|CTOI|planet|ephemer|tagname|posttag|transit|uploaded|community|user.?tag|files|>Tags<',n,re.I)]
        (base/'html_extract.txt').write_text('\n'.join(k for k in lines if k)+'\n')
        summary['html_complete']=ok
    tap='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    for key,sql in [('toi',f'select * from toi where tid={tic}'),('ps',f"select pl_name,hostname,tic_id,pl_orbper,ra,dec from ps where tic_id='TIC {tic}' OR (ra between {ra-.07} and {ra+.07} and dec between {dec-.035} and {dec+.035})")]:
        b=fetch(base,key+'.csv',tap,dict(query=sql,format='csv'))
        if b and b.lstrip()[:1]!=b'<':summary[key]=list(csv.DictReader(b.decode().splitlines()))
    sql=f"SELECT TOP 40 main_id,otype,ra,dec,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},.020))"
    b=fetch(base,'simbad.csv','https://simbad.harvard.edu/simbad/sim-tap/sync',dict(REQUEST='doQuery',lang='adql',format='csv',query=sql))
    if b:summary['simbad']=list(csv.DictReader(b.decode().splitlines()))
    query=' OR '.join(f'"{s}"'for s in aliases)
    for label,url,params in [('datacite','https://api.datacite.org/dois',{'query':'('+query+') AND prefix:10.5281','page[size]':50}),('zenodo','https://zenodo.org/api/records',dict(q=query,size=25)),('arxiv','https://export.arxiv.org/api/query',dict(search_query=' OR '.join('all:"'+s+'"'for s in aliases),max_results=40))]:
        b=fetch(base,label+'.gz',url,params)
        if b:
            try:
                if label=='datacite':
                    val=json.loads(b);summary[label]=dict(n=val['meta']['total'],ids=[item['id']for item in val['data']])
                elif label=='zenodo':
                    val=json.loads(b);summary[label]=dict(n=val['hits']['total'],ids=[v['id']for v in val['hits']['hits']])
                else:
                    result=int(re.search(rb'<opensearch:totalResults[^>]*>(\d+)<',b).group(1));summary[label]=dict(n=result)
            except Exception as e:summary[label]=dict(error=repr(e))
    if not (base/'local_text.json').exists():
        j=local_text(aliases)
        (base/'local_text.json').write_text(json.dumps(j,indent=1)+'\n')
    summary['local_hits']=read(base/'local_text.json')['hits']
    summary['end']=utc()
    (base/'scan.json').write_text(json.dumps(summary,indent=1)+'\n')
    print('SCANNED',idx,tic,{k:len(summary[k])if k in summary else '-'for k in ['toi','ps','local_hits']},summary.get('html_complete'),*[summary.get(k)for k in ['datacite','zenodo','arxiv','stellar']],flush=True)
def arxiv(idx):
    q,tic=coords(idx)
    base=ROOT/str(tic)
    j=read(base/'scan.json');out=[]
    for name in [j['aliases'][3],j['aliases'][1],j['aliases'][4]]+j['aliases'][5:]:
        p='arxiv_'+re.sub('[^A-Za-z0-9-]+','_',name)+'.html.gz'
        b=fetch(base,p,'https://arxiv.org/search/',dict(query='"'+name+'"',searchtype='all',abstracts='show',order='-announced_date_first',size=50))
        if b:
            soup=BeautifulSoup(b,'html.parser');found=soup.select('li.arxiv-result')
            text=' '.join(soup.get_text(' ',strip=True).split()).lower()
            no=any(k in text for k in ['sorry, your query','no results','did not produce any results','did not return any results','sorry, your search','yielded no results'])
            out.append(dict(alias=name,known_empty=no,rows=len(found)if(no or found)else None,titles=[' '.join(n.select_one('.title').stripped_strings) for n in found]))
        else:out.append(dict(alias=name,known_empty=False,rows=None))
        print('ARXIV',idx,name,out[-1]['known_empty'],out[-1]['rows'],flush=True)
        time.sleep(3.1)
    (base/'arxiv_site.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':
    fun={'inspect':inspect,'arxiv':arxiv}[sys.argv[1]]
    for idx in sys.argv[2:]:fun(int(idx))
