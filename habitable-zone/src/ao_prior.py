"""Inspect explicitly public adaptive-optics uploads for the GJ 521 lead."""
from public_records import *
def records(tic):
    d=R/str(tic)
    a=json.loads((d/'exofop.json').read_bytes())
    for row in a.get('files',[]):
        if row.get('ftype')!='Image' or 'Robo-AO'not in row.get('fdesc',''):continue
        m=int(row['fid']);n=row['fname']
        assert n==Path(n).name
        p=d/'uploads'/f'{m}_{n}'
        b=fetch(p,'https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(m))
        if not b:continue
        if n.endswith('.pdf'):
            import pymupdf as pm
            assert b.startswith(b'%PDF-')
            with pm.open(stream=b,filetype='pdf')as doc:
                txt='\n'.join(page.get_text()for page in doc)
                (d/f'{m}_extracted.txt').write_text(txt)
        elif n.endswith('.txt'):
            txt=b.decode()
            assert '<html' not in txt.lower()
        else:continue
        print(tic,m,row['ftag'],p.name,len(b),repr(txt[:274]),flush=True)
if __name__=='__main__':
    for t in sys.argv[1:]:records(int(t))
