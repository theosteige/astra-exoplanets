"""Metadata endpoints only, including control check for older CDS ReadMe paths."""
from hw_static import *
from pathlib import Path
def main():
    if (HW/'catalogs.json').exists()or(HW/'time_lock.json').exists():raise ValueError('locked')
    m=[]
    for lab,s in [('hwo','AJ/170/343'),('gran','MNRAS/543/1974'),('rps','MNRAS/525/1687')]:
        for src in ['https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/'+s+'?format=html&tex=true','https://cdsarc.cds.unistra.fr/ftp/cats/J/'+s+'/ReadMe']:
            q,b=get(src,timeout=20);m.append(q)
            print(lab,q.get('status',q.get('error')),len(b),'FileSummary',b'File Summary' in b,flush=True)
            if q.get('status')in [403,429]:break
            if q.get('status')==200 and b'File Summary' in b and b'J/'+s.encode()in b:
                from bs4 import BeautifulSoup
                txt=BeautifulSoup(b,'html.parser').get_text()if b'<html' in b.lower() else b.decode('latin-1')
                (HW/(lab+'_ReadMe.txt')).write_text(txt)
                break
            time.sleep(.65)
        if q.get('status')==429:break
        time.sleep(.5)
    jwrite(HW/'catalogs.json',m)
if __name__=='__main__':main()
