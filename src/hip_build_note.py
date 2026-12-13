"""Typeset the research note in place. Provide page numbers for local review."""
from pathlib import Path
import typst,sys,subprocess
from collections import Counter
src=Path('reports/hip8152.typ')
out=Path('reports/HIP8152.pdf')
tmp=Path('results/hip8152/print_checks')
tmp.mkdir(exist_ok=True)
try:
    _,warnings=typst.compile_with_warnings(str(src),output=str(out),root='.')
except typst.TypstError as ex:
    print(getattr(ex,'diagnostic',ex));raise SystemExit(1)
for w in warnings[:6]:print(getattr(w,'diagnostic',w))
raw=subprocess.check_output(['pdftotext','-layout',str(out),'-']).decode()
(tmp/'PDF.txt').write_text(raw)
pages=raw.strip().split('\x0c')
print(out,len(pages),'pages,',out.stat().st_size,'bytes,',len(warnings),'warnings')
for i,p in enumerate(pages,1):
    top=[s.strip() for s in p.splitlines() if s.strip()]
    print(i,len(p.split()),(top[1] if len(top)>1 else top[0])[:60])
    if str(i) in sys.argv or 'all' in sys.argv:
        subprocess.run(['pdftoppm','-f',str(i),'-l',str(i),'-scale-to','984','-png','-singlefile',str(out),str(tmp/f'page_{i:02d}')],check=True)

