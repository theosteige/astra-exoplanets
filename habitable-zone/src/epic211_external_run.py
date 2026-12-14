"""Fix a status field parser before the first image was scored.

The exact string PASS_GCLASS2 matched only 22 of 26 intended rows. The other
four also have usable class 2 transits and a suffix indicating a small number
of class 1 or 3 visits, discarded in the frozen windows reader. Original
run exited at the count assertion, before constructing any detection map.
"""
from epic211_external import *
import inspect as inspect_module
for line in (EXT/'plan.sha256').read_text().splitlines():
    h,path=line.split(maxsplit=1)
    assert sha(EXT/path)==h
src=inspect_module.getsource(analyze)
match="q.control_status.eq('PASS_GCLASS2')"
assert src.count(match)==1
source=src.replace(match,"q.control_status.str.startswith('PASS_GCLASS2')")
exec(compile(source,'epic211_external.py','exec'))
if __name__=='__main__':analyze()
