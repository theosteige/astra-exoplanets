"""Query public catalog tables and record exact evidence for a name and period check."""
from tic425_priority import *
import fitz
def radius():
    q={'-source':'J/A+A/703/A8/table2','-out.all':'','-out.max':'1500'}
    for h in ['vizier.cds.unistra.fr','vizier.cfa.harvard.edu']:
        x=get(h+'.radius.tsv','https://'+h+'/viz-bin/asu-tsv?'+urlencode(q))
        if x and b'425561347'in x:
            rows=[r for r in x.decode(errors='replace').splitlines()if r and not r.startswith('#')]
            print(*rows[:2],sep='\n')
            matches=[r for r in rows[3:] if '425561347'in r or '2215.' in r]
            assert matches
            print(matches[:4],flush=True)
            (P/'radius.tsv').write_text('\n'.join(rows[:3]+matches)+'\n')
            return
def brno():
    x=get('brno.pdf','https://www.vut.cz/www_base/zav_prace_soubor_verejne.php?file_id=280026')
    if x and x[:4]==b'%PDF':
        doc=fitz.open(stream=x,filetype='pdf')
        out=[]
        for i,p in enumerate(doc):
            data=' '.join(p.get_text().split())
            if not i: print(data[:245])
            for key in ['425561347','2215','14.245','14,245','2.2161','5.777']:
                j=data.find(key)
                if j>=0:
                    print(i+1,key,data[max(0,j-50):j+75],flush=True)
                    out.append([i+1,key,data.count(key)])
        pd.DataFrame(out,columns=['page','key','count']).to_csv(P/'brno.csv',index=False)
if __name__=='__main__':
    for k in sys.argv[1:]:globals()[k]()
