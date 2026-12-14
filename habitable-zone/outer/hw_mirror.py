"""Query CfA catalogue lookup only. The field-selection pages never request science."""
from hw_static import *
from bs4 import BeautifulSoup
def main():
    p=HW/'mirror.json'
    if p.exists()or(HW/'time_lock.json').exists():raise ValueError('locked')
    logs=[]
    for key,sub in [('hwo','J/AJ/170/343'),('gran','J/MNRAS/543/1974'),('rps','J/MNRAS/525/1687')]:
        u='https://vizier.cfa.harvard.edu/viz-bin/VizieR-2'
        m,b=get(u,{'-source':sub,'-meta':'1'},40);data=[];logs.append(m)
        if m.get('status')==200:
            dom=BeautifulSoup(b,'html.parser')
            for r in dom.find_all('tr'):
                vals=[s.get('value','')for s in r.select('input[name="-source"]')if s.get('value','').startswith(sub+'/')]
                if vals:
                    t=r.get_text(' ',strip=True).replace('\n',' ')[:480];data.append(dict(name='|'.join(vals),text=t))
            m['tables']=data
            desc=[v.strip()for v in dom.get_text(' ',strip=False).splitlines()if v.strip() and (sub in v or re.search(r'SPORES|Harada|166620',v))]
            m['scope']=desc[:15]
            if data:write(HW/(key+'_tables.csv'),data)
        print(key,m.get('status',m.get('error')),len(data),str(m.get('scope',[]))[:330],flush=True)
        if m.get('status') in (403,429):break
        time.sleep(.7)
    jwrite(p,logs)
if __name__=='__main__':main()
