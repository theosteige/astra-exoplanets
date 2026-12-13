"""Audit public ExoFOP target JSON, tags and the associated upload inventory."""
from external5709 import *
import subprocess,io,zipfile
from collections import Counter
def scan():
    check();OUT.mkdir(parents=True,exist_ok=True)
    entry=json.loads((REF/'exofop.json').read_bytes())
    print('parameters',[(v.get('per'),v.get('epoch')) for v in entry['planet_parameters']if v.get('per')])
    rx=re.compile(r'(?i)(?<![0-9])(?:50\.60[0-9]*|5709\.0[2-9]|286813592\.0[2-9]|(?:period|P\s*=)\s*50\.[0-9]+|(?:second|additional|new) (?:candidate|planet|signal|period))')
    print('JSON hits',rx.findall(json.dumps(entry))[:12])
    e=json.loads((P/'main.json').read_bytes())
    p,t0=e['period_d'][2],e['t0_btjd'][2]
    rows=[];windows=[]
    for obj in entry['files']:
        tag=obj['ftag'];name=obj['fname'];id=obj['fid']
        f=REF/'uploads'/(str(id)+'_'+name)
        u='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(id)
        r=dict(id=id,tag=tag,name=name,type=obj['ftype'],url=u,bytes=0,sha256='',check='unavailable',matches='')
        rows.append(r)
        if not f.is_file():continue
        b=f.read_bytes();r['bytes']=len(b);r['sha256']=hashlib.sha256(b).hexdigest()
        assert r['sha256']==json.loads(f.with_suffix(f.suffix+'.meta').read_text())['sha256']
        assert not b.lstrip().startswith(b'<!DOCTYPE html')
        txt='';ex=f.suffix.lower()
        if ex=='.pdf':
            assert b.startswith(b'%PDF')
            try:txt=subprocess.check_output(['pdftotext','-layout',str(f),'-'],stderr=subprocess.DEVNULL).decode('utf-8','replace')
            except Exception:
                import pymupdf
                with pymupdf.open(f)as h:txt=' '.join(q.get_text()for q in h)
            r['check']='PDF text' if txt.strip() else 'PDF metadata only'
        elif ex in ['.txt','.plotcfg','.apertures','.dat','.tbl','.ps','.csv']:
            txt=b.decode('latin1');r['check']='text'
            if ex=='.tbl' and 'measurements' in name:
                lines=txt.splitlines()
                fields=lines[0].split();idx=fields.index('BJD_TDB')
                times=[float(q.split()[idx])-2457000 for q in lines[1:]if q.strip()]
                offset=[(t-t0)-p*round((t-t0)/p)for t in times]
                windows.append(dict(fid=id,file=name,first_btjd=min(times),last_btjd=max(times),n=len(times),
                    nearest_day=min(abs(v)for v in offset),inside=sum(abs(v)<e['duration_h'][2]/48. for v in offset)))
                txt=lines[0];r['check']='header and exposure timing'
            elif ex=='.dat'and 'subset' in name:
                txt=txt[:180];r['check']='data header'
            elif ex=='.ps':r['check']='PostScript text'
        elif ex in ['.fits','.fit','.fz']:
            from astropy.io import fits
            with fits.open(f,memmap=False) as h:txt=' '.join(str(z.header)for z in h)
            r['check']='FITS headers'
        elif ex in ['.jpg','.jpeg','.png']:
            from PIL import Image
            with Image.open(f)as im:txt=' '.join(str(v)for v in im.info.values()if isinstance(v,str))
            r['check']='image metadata only'
        elif ex=='.zip':
            from PIL import Image
            with zipfile.ZipFile(f)as z:
                assert sum(i.file_size for i in z.infolist())<16000000
                txt=' '.join(z.namelist())
                for member in z.infolist():
                    if member.is_dir():continue
                    assert member.filename.lower().endswith('.png')
                    with Image.open(io.BytesIO(z.read(member))) as im:
                        txt+=' '+' '.join(v for v in im.info.values()if isinstance(v,str))
            r['check']='zip inventory and image metadata'
        else:r['check']='description only'
        m=rx.findall(txt+' '+str(obj))
        r['matches']=' '.join(m[:6])
    print('total',len(rows),'unique',len(set(r['id']for r in rows)),'missing',sum(not r['bytes']for r in rows))
    print('checked',Counter(r['check']for r in rows))
    print('tags',Counter(r['tag']for r in rows))
    print('hits',[(r['id'],r['matches'])for r in rows if r['matches']])
    print('windows',[(x['fid'],x['n'],round(x['nearest_day'],3))for x in windows])
    for d,fn in [(rows,'exofop_checks.csv'),(windows,'timing.csv')]:
        if not d:continue
        with (OUT/fn).open('w')as f:
            w=csv.DictWriter(f,d[0].keys(),lineterminator='\n');w.writeheader();w.writerows(d)
if __name__=='__main__':scan()
