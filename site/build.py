"""Build a completely offline WebGL document or a progressive static website.

python3 build.py                               # 8K maps, single file
python3 build.py mobile dist/mobile.html        # 4K maps, single file
python3 build.py web dist/site/index.html       # static website with local assets
python3 build.py preview qa/inline.html null true
"""
from __future__ import annotations

import base64
import json
import shutil
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
assets = here / 'assets'
MIME = {'.jpg':'image/jpeg', '.png':'image/png', '.woff2':'font/woff2',
        '.m4a':'audio/mp4', '.mp4':'video/mp4'}
TEXTURES = {
    'earth', 'cloud', 'lights', 'normal', 'specular', 'moon', 'saturn', 'ring',
    'azure', 'galaxy', 'sky', 'plasma', 'density'
}
CODE = {
    'STYLE':'interface.css', 'ENGINE':'engine.js', 'PIPELINE':'pipeline.js',
    'SCENE':'journey.js', 'TARGETING':'targeting.js', 'CONTROL':'control.js',
    'SOUND':'sound.js', 'DATA':'transit.json', 'PHOTO':'photo.js'
}


def uri(file):
    return 'data:'+MIME[file.suffix]+';base64,'+base64.b64encode(file.read_bytes()).decode()


def maps(edition):
    dest = {f.stem:f for f in sorted((here/edition).glob('*.*'))
            if f.suffix in {'.jpg','.png'} and f.stem in TEXTURES}
    if set(dest) != TEXTURES:
        raise FileNotFoundError(f"Missing {sorted(TEXTURES - set(dest))} in {edition}/")
    return dest


def pack(edition='assets', path='dist/index.html', test='null', embedded='false', check=''):
    out = Path(path).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    web = here/'web'
    streaming = edition == 'web'
    if streaming and out.parent in (here, web, assets):
        raise ValueError('Build the streaming version into its own directory, e.g. dist/site')
    def resource(file, directory='assets'):
        if not streaming:
            return uri(file)
        link = Path(directory)/file.name
        dest = out.parent/link
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(file, dest)
        return link.as_posix()
    content = (web/'index.html').read_text()
    for key, file in CODE.items():
        content = content.replace('@'+key+'@', (web/file).read_text())
    shaders = {f.name:f.read_text() for f in sorted((here/'shaders').glob('*.*'))
               if f.suffix in {'.glsl','.frag','.vert'}}
    upgrades = {}
    fallback = None
    if streaming:
        # A small first pass is enough to start flying. Swap in the large maps
        # behind the running scene. Identical assets never need a second fetch.
        base = maps('compact')
        textures = {k:resource(v, 'lite') for k,v in base.items()}
        for tier, folder in [('mobile','medium'), ('assets','hd')]:
            upgrades[tier] = {k:resource(p, folder) for k,p in maps(tier).items()
                              if k not in ('density','ring')}
        movie = here/'dist/web-film.mp4'
        fallback = resource(movie if movie.is_file() else assets/'web-film.mp4')
        for f in [assets/'LICENSE-dmsans.txt', here/'CREDITS.md']:
            if f.exists():
                resource(f)
    else:
        if edition not in {'assets','mobile','preview','compact'}:
            raise ValueError('Unknown edition '+edition)
        textures = {k:uri(p) for k,p in maps(edition).items()}
    # Keep the declarations before the maps small for fast first paint.
    for token, value in {
        'EMBED':embedded, 'TEST':test, 'CHECK':check,
        'SANS':resource(assets/'sans.woff2'), 'SCORE':resource(assets/'first-light.m4a'),
        'WIDE':resource(web/'posters/wide.jpg'), 'TALL':resource(web/'posters/tall.jpg'),
        'UPGRADES':json.dumps(upgrades), 'MOVIE':json.dumps(fallback),
        'SHADERS':json.dumps(shaders), 'FILES':json.dumps(textures)
    }.items():
        content = content.replace('@'+token+'@', value)
    if not streaming:
        content+='\n<!--\n'+(assets/'LICENSE-dmsans.txt').read_text().replace('--','- -')+'\n-->\n'
    out.write_text(content)
    print(str(path), round(out.stat().st_size/1048576,2), 'MiB')


if __name__=='__main__':
    pack(*sys.argv[1:])

