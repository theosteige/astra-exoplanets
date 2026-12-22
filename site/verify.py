"""Local checks for the offline document, streaming assets, photometry and film."""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from build import here, pack, maps, TEXTURES

def digest(p):
    sha=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):
            sha.update(chunk)
    return sha.hexdigest()


def entries(folder):
    return {p.relative_to(folder):digest(p) for p in folder.rglob('*')
            if p.is_file() and not p.name.startswith('.')}


def check_data(release):
    path=here/'web/transit.json'
    assert digest(path)=='218938f3cda1300f85cae3ba6ecc4c94b21656c005a35df796776850a43715c0', 'Transit file changed'
    data=json.loads(path.read_text())
    curve=data['model']
    assert len(curve)==481 and len(data['samples'])==22
    assert all(a[0]<b[0] and a[2]<b[2] for a,b in zip(curve,curve[1:]))
    assert all(math.isfinite(v) for row in curve for v in row)
    assert all(v<=0 for _,v,_,_ in curve)
    assert curve[240][0]==0 and curve[240][1]==-1283.657
    assert curve[0][1]==curve[-1][1]==0
    if release:
        visits=json.loads((release/'figures/visit_data.json').read_text())
        assert data['samples']==[p[:2] for p in visits['pdc']['fold']['discovery']['30']]
        assert len([r for r in visits['pdc']['rows'] if not r['test']])==7
        summary=release/'checks/summary.csv'
        with summary.open() as f:
            mid={row['name']:float(row['mid']) for row in csv.DictReader(f) if row['tag']=='rotation'}
        config=(here/'web/journey.js').read_text().split('const CONSTANTS={')[1].split('}')[0]
        constants={pair.split(':')[0]:float(pair.split(':')[1]) for pair in config.split(',')}
        for symbol,column,decimals in [('period','period0',8),('hours','hours0',3),
                                       ('ratio','k0',5),('b','b0',3),('earths','radius0',2)]:
            assert math.isclose(constants[symbol],round(mid[column],decimals)),symbol
        assert round(-mid['depth0'],3)==curve[240][1]
        assert constants['lightYears']==round(3261.56/14.089)
        print('Release match · 7 discovery events, 22 TESS points, 481 joint-model positions')


def check_page(p,streaming):
    page=p.read_text()
    assert not re.search(r'@[A-Z]{2,}@|<a\s|<iframe|/Users/|file://|field notes|\.pdf|github\.com/theosteige',page,re.I)
    assert 'CC BY 4.0' in page and 'NASA' in page and 'candidate' in page
    assert 'const test=null,embedded=false' in page
    assert 'const shaders=' in page and 'webgl2' in page
    assert page.count('data-mode=')==4
    script=page.split('<script>')[1].split('</script>')[0]
    if streaming:
        assert 'data:audio/' not in page and 'data:image/jpeg' not in page
        assert (p.parent/'assets/web-film.mp4').is_file()
        refs=re.findall(r'(?:assets|lite|hd|medium)/[a-z0-9.-]+',page)
        assert all((p.parent/key).is_file() for key in refs)
        assert len(set(refs))>=39
    else:
        assert page.count('data:image/jpeg;base64,')==14
        assert page.count('data:image/png;base64,')==1
        assert page.count('data:audio/mp4;base64,')==1
        assert 'const soundtrack=\'data:audio/mp4;' in page
        assert 'upgrades={},movie=null' in page
        assert not re.search(r'\bfetch\(|XMLHttpRequest|\bimport\s*\(',script)
    assert 'src="http' not in page and 'href="http' not in page
    if shutil.which('node'):
        res=subprocess.run(['node','--check','-'],input=script,text=True,capture_output=True)
        if res.returncode:
            raise RuntimeError(res.stderr[-450:])


def movies():
    for p,res,fps,codec in [('TOI-2215-4K.mp4',(3840,2160),60,'hevc'),
                            ('flight.mp4',(1920,1080),30,'h264'),
                            ('web-film.mp4',(1280,720),30,'h264')]:
        f=here/'dist'/p
        probe=json.loads(subprocess.check_output(['ffprobe','-v','error','-of','json','-show_streams',str(f)]))
        v,a=probe['streams']
        assert (v['width'],v['height'])==res and int(v['nb_frames'])==120*fps
        assert v['codec_name']==codec and a['codec_name']=='aac'
        assert float(a['duration'])==float(v['duration'])==120.
        assert a['channels']==2 and a['sample_rate']=='48000'
        assert v['color_space']=='bt709' and v['r_frame_rate']==str(fps)+'/1'
        print(f'{p} · {res[0]} × {res[1]} · {fps} fps · stereo · 120 s')
    assert digest(here/'dist/web-film.mp4')==digest(here/'assets/web-film.mp4')
    assert (here/'assets/web-film.mp4').stat().st_size<25*1024**2


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--release',type=Path)
    p.add_argument('--films',action='store_true')
    p.add_argument('--output',type=Path,default=here/'dist')
    args=p.parse_args()
    check_data(args.release)
    for variant in ['compact','mobile','assets']:
        assert set(maps(variant))==TEXTURES
        assert digest(maps(variant)['density'])==digest(here/'assets/density.jpg')
    with tempfile.TemporaryDirectory() as tmp:
        for edition,name in [('assets','index.html'),('web','site/index.html')]:
            doc=args.output/name
            pack(edition,Path(tmp)/name)
            check_page(doc,edition=='web')
            assert digest(doc)==digest(Path(tmp)/name),'Packaged HTML is out of date'
            if edition=='web':
                assert entries(doc.parent)==entries(Path(tmp)/'site'),'Streaming files are out of date'
    if shutil.which('node'):
        subprocess.run(['node',str(here/'tests/geometry.mjs')],check=True)
    if args.films:
        movies()
    print('Builds reproduced. No outgoing page links, local paths or external script requests.')


if __name__=='__main__':
    main()

