from metadata import *
from bs4 import BeautifulSoup
def schema(k,src):
 name=k+'_field.html'
 p=fetch(name,'https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':src})
 if not p:return
 soup=BeautifulSoup(p,'html.parser');out=[]
 for tr in soup.find_all('tr'):
  inp=tr.find('input',attrs={'name':'-out'})
  if inp:
   out.append((inp.get('value'),' '.join(tr.stripped_strings)[:200]))
 print(k,src,len(out))
 save(P/(k+'_schema.json'),out)
for key,src in [('h2','J/ApJS/225/9/table2'),('h3','J/ApJS/225/9/table3'),('h5','J/ApJS/225/9/table5'),('h8','J/ApJS/225/9/table8'),('k2','J/AJ/157/171/table2')]:schema(key,src)
