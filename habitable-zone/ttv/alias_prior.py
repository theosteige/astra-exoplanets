"""Extended identifier search across public bibliographic metadata only."""
from priorities import *
def run():
 v=aliases();result={}
 for key in [1422,2529,3444]:
  p=load(BASE/f'{key}.json')
  names=list(dict.fromkeys(v[key]['terms']+[x.strip().split()[-1]if x.strip().startswith('Gaia DR')else x.strip() for x in p['names'].split(',')]))
  if key==1422:names+=['Kepler-296 g','Kepler-296g','KOI-1422.06']
  if key==2529:names+=['Kepler-436 d','Kepler-436d','KOI-2529.03']
  if key==3444:names+=['KOI-3444.05']
  args={'advanced':'1'}
  for j,name in enumerate(names):
   s=f'terms-{j}-'
   args[s+'operator']='OR'if j else'AND';args[s+'term']=f'"{name}"';args[s+'field']='all'
  args.update({'classification-physics_archives':'all','classification-include_cross_list':'include','date-filter_by':'all_dates','date-date_type':'submitted_date','abstracts':'hide','size':50,'order':'-announced_date_first'})
  b=fetch(f'priority/{key}.advanced.html','https://arxiv.org/search/advanced',args)
  info=dict(names=names)
  if b:
   doc=BeautifulSoup(b,'html.parser')
   info['titles']=[e.get_text(' ',strip=True)for e in doc.select('li.arxiv-result .title')]
   info['message']=' '.join(doc.get_text(' ',strip=True).split())[:610]
  result[key]=info
  save(BASE/'aliases.json',result)
  print(key,len(names),len(info.get('titles',[])),info.get('message','')[138:235],flush=True)
  time.sleep(3.2)
if __name__=='__main__':run()
