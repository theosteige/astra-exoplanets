"""Set aside any star without both required sign fits before unsealing."""
from pathlib import Path
from temper_test import C,write,json,sys
def pair(name):
    root=C/name;src=root/'forecasts.json'
    assert not (root/'prospective.json').exists()
    rows=json.loads(src.read_bytes())
    lacks=[r for r in rows if not r['benchmark'] and {z['sign'] for z in r['trials']}!={1,-1}]
    if not lacks:return
    assert all(not(Path('temper_reserved')/str(r['KIC'])).exists() for r in rows)
    old=root/'all_discovery_forecasts.json'
    if not old.exists():old.write_bytes(src.read_bytes())
    assert old.read_bytes()==src.read_bytes()
    write(root/'set_aside.json',lacks)
    paired=root/'paired.tmp'
    write(paired,[r for r in rows if r not in lacks])
    assert not (root/'prospective.json').exists() and old.read_bytes()==src.read_bytes()
    paired.replace(src)
    print([r['KIC']for r in lacks])
if __name__=='__main__':pair(sys.argv[1])
