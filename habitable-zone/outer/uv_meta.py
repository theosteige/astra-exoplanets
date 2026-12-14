"""Only catalogue descriptions for old UVES programmes. No individual measurements."""
from nv_viz import *
UV=Path('uves')
SOURCES={'z09':'J/A+A/505/859','b19':'J/AJ/158/251'}
def descriptions():
    for sid,cat in SOURCES.items():
        f=UV/(sid+'_readme.json')
        if f.exists():continue
        d,b=get('https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/'+cat.replace('+','%2B'),{'format':'html','tex':'true'})
        if d.get('status')==429:raise RuntimeError('cooldown')
        if d.get('status')==200:
            x=unescape(re.sub(r'<[^>]*>','',b.decode(errors='replace')))
            x='\n'.join(x.splitlines())
            if 'Byte-by-byte' in x:
                p=UV/(sid+'_readme.txt')
                p.write_text(x)
                d['converted']=dig(p)
        jwrite(f,d);print(sid,d.get('status'),len(b),'converted'in d)
        time.sleep(1.1)
    for sid,cat in SOURCES.items():
        f=UV/(sid+'_description.json')
        if f.exists():continue
        d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':cat},18)
        if d.get('status')==429:raise RuntimeError('cooldown')
        tables=table_rows(b)
        jwrite(f,dict(d,tables=tables));print(sid,d.get('status'),tables)
        time.sleep(1.1)
if __name__=='__main__':descriptions()
