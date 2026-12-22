"""Probe individual 8K texture uploads under a small HTML preview size cap."""
from pathlib import Path
import sys

site = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(site))
import build

path = site/'qa/large.html'
original = build.maps
selection = sys.argv[1:]
if not selection:
    raise SystemExit('Select one or more maps')
full=original('assets')
def maps(edition):
    return {**original('compact'),**{name:full[name] for name in selection}}
build.maps=maps
real=build.uri
# The audio is tested separately. Leave room under the preview size limit.
build.uri=lambda file: '' if file.suffix=='.m4a' else real(file)
progress=1 if 'azure' in selection else .168 if 'moon' in selection else .79 if 'plasma' in selection else 0
build.pack('compact',path,f'[{progress},503]','true',
           "console.log('MAP WIDTHS',JSON.stringify(gfx.loaded),'GL',gfx.gl.getError())")

