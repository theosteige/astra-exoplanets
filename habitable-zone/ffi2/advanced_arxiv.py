"""Official all-time arXiv advanced form, OR applied to every quoted alias."""
from records import *
def params(aliases):
    p={'advanced':'1'}
    for i,v in enumerate(aliases):
        key=f'terms-{i}-'
        p[key+'operator']='OR' if i else 'AND'
        p[key+'term']=f'"{v}"';p[key+'field']='all'
    p.update({'classification-physics_archives':'all','classification-include_cross_list':'include','date-filter_by':'all_dates','date-date_type':'submitted_date','abstracts':'show','size':50,'order':'-announced_date_first'})
    return p
def query(j,names,f='arxiv_advanced.html.gz'):
    b=fetch(j,f,'https://arxiv.org/search/advanced',params(names))
    if not b:return None
    page=BeautifulSoup(b,'html.parser')
    t=' '.join(page.get_text(' ',strip=True).split());z=page.select('li.arxiv-result')
    return page,t,z
if __name__=='__main__':
    for i,idx in enumerate([9,1090,1522,3528,4473,6170]):
        if i:time.sleep(4.1)
        _,tic=coords(idx);base=ROOT/str(tic);orig=read(base/'scan.json')
        assert not Path('forecasts/'+str(orig['g'])+'.json').exists()
        x=query(base,orig['aliases'])
        if not x:continue
        soup,msg,found=x
        print('ADVANCED',idx,tic,len(found),msg[310:790],flush=True)
