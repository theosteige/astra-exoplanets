"""CfA table field dictionaries only via VizieR-3. No rows."""
from hw_mirror import *
BASE='J/AJ/170/343/'
def main():
    p=HW/'columns.json'
    if p.exists()or(HW/'time_lock.json').exists():raise ValueError('locked')
    logs=[];fields=[];known={r['name']for r in read(HW/'hwo_tables.csv')}
    for table in ['table3','table9','table6','inst','table7','table5']:
        assert BASE+table in known
        m,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':BASE+table},40);logs.append(m)
        if m.get('status')==200:
            dom=BeautifulSoup(b,'html.parser');j=0
            for it in dom.select('input[name="-out"]'):
                tag=it.get('value','')
                r=it.find_parent('tr')
                if r is None:continue
                text=' '.join(r.get_text(' ',strip=True).split())
                fields.append(dict(table=table,key=tag,text=text[:340]));j+=1
            print(table,j,' '.join(f['key']for f in fields if f['table']==table),flush=True)
        else:print(table,m.get('status',m.get('error')),flush=True)
        if m.get('status')in [403,429]:break
        time.sleep(.7)
    jwrite(p,logs)
    if fields:write(HW/'columns.csv',fields)
if __name__=='__main__':main()
