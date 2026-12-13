"""Refresh external literature search using object and name indexes."""
from tic425_priority import *
from urllib.parse import quote
def simbad():
    sql="""SELECT r.bibcode, r.title, r.doi FROM has_ref AS h JOIN ref AS r ON h.oidbibref=r.oidbib WHERE h.oidref=7411030"""
    for name in ['simbad.harvard.edu']:
        url='https://'+name+'/simbad/sim-tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql))
        x=get('simbad.csv',url)
        if x and b'bibcode' in x[:120]:
            a=pd.read_csv(PRO/'simbad.csv');a.to_csv(P/'simbad.csv',index=False)
            for u in a.itertuples():print(u.bibcode,str(u.title)[:102],flush=True)
            break
def arxiv():
    for n,term in enumerate(['"TOI-2215"','"425561347"']):
        u='https://arxiv.org/search/?'+urlencode(dict(query=term,searchtype='all',abstracts='show',order='-announced_date_first',size=50))
        b=get(f'arx_{n}.html',u)
        if b:
            soup=BeautifulSoup(b,'html.parser')
            print(' '.join(soup.stripped_strings)[-780:-310],flush=True)
        time.sleep(5.)
def search():
    queries=['"TOI-2215"','"TIC 425561347"','"TYC 7414-326-1"','"19041755-3221152"','"TOI 2215"']
    totals=[]
    for n,q in enumerate(queries):
        u='https://api.openalex.org/works?'+urlencode(dict(search=q,select='id,doi,title,publication_date',per_page=100))
        b=get(f'oa_full_{n}.json',u)
        if b:
            v=json.loads(b);print(q,v['meta']['count'],[(r['title']or'')[:57]for r in v['results'][:4]],flush=True)
            totals+=[dict(query=q,**r)for r in v['results']]
        time.sleep(1.)
    pd.DataFrame(totals,columns=['query','id','doi','title','publication_date']).to_csv(P/'fulltext_index.csv',index=False)
if __name__=='__main__':
    for k in sys.argv[1:]:globals()[k]()
