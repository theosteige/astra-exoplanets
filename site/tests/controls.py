"""Generate a deterministic document for checking the real controls and renderer."""
from pathlib import Path
import sys

site = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(site))
from build import pack

height = int(sys.argv[1]) if len(sys.argv)>1 else 625
edition = sys.argv[2] if len(sys.argv)>2 else 'compact'
full = 'false' if '--fast' in sys.argv else 'true'
path = site/f'qa/controls-{height}.html'
pack(edition, path, f'[0,{height},10,{full}]', 'true', (site/'tests/controls.js').read_text())
path.write_text(path.read_text().replace("const clock=()=>performance.now()*.001","const clock=()=>test[2]"))

