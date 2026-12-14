"""Use aggregate availability columns in the public directory only."""
from catalogs import *
from bs4 import BeautifulSoup
def run():
 b=fetch('exoclock_planet_directory.html','https://www.exoclock.space/database/planets',cap=18_000_000)
 d=BeautifulSoup(b,'html.parser')
 q=pd.read_csv('published.csv');s=pd.read_csv('sample.csv');rows=[]
 for e in d.select('a[href^="/database/planets/Kepler-"]'):
  pl=e['href'].strip('/').split('/')[-1]
  match=q[q.pl_name.str.replace(' ','')==pl]
  if not len(match):continue
  par=e.find_parent('tr').find_all('td')
  v=[w.get_text(' ',strip=True)for w in par[1:5]]
  rows.append(dict(planet=pl,KIC=int(match.KIC.iloc[0]),role=s[s.KIC==match.KIC.iloc[0]].role.iloc[0],exoclock=v[0],space=v[1],ETD=v[2],literature=v[3]))
 print(rows)
 save(P/'ground.json',dict(source=digest(P/'exoclock_planet_directory.html'),scope='Aggregate counts only. Observation identities and times not requested.',overlap=rows))
if __name__=='__main__':run()
