"""Check all ExoFOP static image attachments without opening photometric uploads."""
import json,sys,re,time,hashlib
from pathlib import Path
import pymupdf as fitz
from astropy.io import fits
from public_records import R,fetch
import io
REPORTS=Path(__file__).resolve().parents[1]/'reports'
def audit(name):
    tab=[]
    for tic in json.loads((REPORTS/name/'targets.json').read_bytes()):
        dst=R/tic
        entries=json.loads((dst/'exofop.json').read_bytes())
        for rec in entries['files']:
            if rec['ftype']!='Image':continue
            fid=str(rec['fid'])
            assert fid.isdigit() and re.fullmatch(r'[A-Za-z0-9._-]+',rec['fname'])
            path=dst/'imaging'/rec['fname']
            b=fetch(path,f'https://exofop.ipac.caltech.edu/tess/get_file.php?id={fid}')
            if b is None:
                tab.append(dict(tic=tic,id=fid,status='inaccessible'))
                continue
            meta=json.loads(path.with_suffix(path.suffix+'.meta').read_bytes())
            assert b'<html' not in b[:256].lower()
            if path.suffix=='.pdf':
                with fitz.open(stream=b,filetype="pdf") as doc:
                    text='\n'.join(p.get_text() for p in doc)
            elif path.suffix in ['.txt','.dat']:text=b.decode('latin1')
            elif path.suffix=='.fits':
                with fits.open(io.BytesIO(b)) as ff:
                    text='\n'.join(str(c)for h in ff for c in h.header.cards if c.keyword in ['COMMENT','OBJECT','HISTORY','DATE-OBS','FILTER'])
            else: raise ValueError(rec)
            matches=[s for s in text.splitlines() if re.search(r'planet|ctoi|\btoi\b|candidate|ephemeris|period|eclips|transit|companion|neighbor|binary',s,re.I)]
            print(tic,fid,repr(text[:48]),matches[:2],flush=True)
            tab.append(dict(tic=tic,id=fid,file=path.name,meta=meta,length=len(text),matches=matches,excerpt=text[:380]))
            time.sleep(.35)
    (REPORTS/name/'imaging.json').write_text(json.dumps(tab,indent=2)+'\n')
if __name__=='__main__':
    for name in sys.argv[1:]:audit(name)

