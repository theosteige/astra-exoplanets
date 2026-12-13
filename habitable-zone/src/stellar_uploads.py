"""Inventory and inspect public imaging files. Defer time series until separately allocated."""
from public_records import *
from astropy.io import fits
import numpy as np
from PIL import Image
DOC=Path(__file__).resolve().parents[1]/'provenance'/'exofop'
def audit(tic,period=None):
    d=R/str(tic);a=json.loads((d/'exofop.json').read_bytes())
    def meta(n):return json.loads((d/(n+'.meta')).read_text())
    exp=r'(?i)(?<!\d)(?:'+re.escape(f'{period:.2f}'[:-1])+r'\d*|new (?:candidate|planet)|secondary (?:transit|dimming)|additional (?:candidate|planet)|KOI[- ]?0?1702\.0[2-9]|Kepler[- ]?1650 c)'if period is not None else r'(?i)additional planet'
    p=re.compile(exp)
    # Preserve the alias strings but omit names and addresses of human observers.
    result=dict(tic=tic,aliases=a['basic_info'].get('star_names'),raw=meta('exofop.json'),html=meta('exofop.html.gz'),archive_ps=meta('ps.csv'),archive_toi=meta('toi.csv'),planet_parameters=[{k:z.get(k)for k in ['per','epoch','pdate','ptag']}for z in a.get('planet_parameters',[])],query=exp,raw_hits=p.findall(json.dumps(a)),sections={k:len(v)for k,v in a.items()if isinstance(v,list)},uploads=[])
    result['html_hits']=list(set(p.findall(gzip.decompress((d/'exofop.html.gz').read_bytes()).decode('utf-8',errors='ignore'))))[:10]
    for row in a.get('files',[]):
        desc=str(row.get('fdesc',''));fid=int(row['fid']);name=row['fname'];assert Path(name).name==name
        record=dict(id=fid,tag=row['ftag'],name=name,category=row['ftype'],description_hits=p.findall(desc),method='deferred')
        result['uploads'].append(record)
        if row.get('ftype')not in ['Image','Spectrum']:continue
        out=d/'uploads'/f'{fid}_{name}'
        url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+str(fid)
        b=fetch(out,url)
        if not b:
            record['method']='failed';continue
        record.update(meta('uploads/'+out.name))
        if b[:10].lower().startswith((b'<html',b'<!doctype')):raise ValueError('not attachment')
        suffix=out.suffix.lower()
        if suffix in ['.fits','.fit']:
            with fits.open(io.BytesIO(b),memmap=False)as f:
                check='\n'.join(' '.join(str(z.header.get(k,''))for k in z.header if k.startswith(('OBJ','TARG','PERIOD','PLANET','HISTORY','COMMENT','ORIGIN','TYPE','FILTER','TITLE')))for z in f)
                record.update(method='FITS header inspection',dimensions=[list(z.data.shape)if z.data is not None else []for z in f],hits=p.findall(check)[:24])
        elif suffix in ['.jpg','.png','.jpeg']:
            with Image.open(io.BytesIO(b))as im:
                record.update(method='Raster dimensions and metadata',size=list(im.size),hits=p.findall(str(im.info))[:24])
                im.verify()
        elif suffix in ['.txt','.src','.eps','.tbl','.dat','.csv']:
            txt=b.decode('latin-1')
            if suffix=='.eps':
                # Labels and comments, excluding vector drawing commands and coordinates.
                txt='\n'.join(s for s in txt.splitlines()if s.startswith('%')or '('in s)
            record.update(method='text and labels',hits=p.findall(txt)[:24])
        else:record['method']='downloaded only'
        print(tic,fid,record['method'],record.get('hits'),flush=True)
    ar=d/'arxiv.json'
    if ar.is_file():result['arxiv']=json.loads(ar.read_text())
    DOC.mkdir(exist_ok=True,parents=True)
    (DOC/f'{tic}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(tic,'raw',result['raw_hits'][:8],'html',result['html_hits'][:8],len(result['uploads']),flush=True)
if __name__=='__main__':audit(int(sys.argv[1]),float(sys.argv[2])if len(sys.argv)>2 else None)
