"""Execute the frozen search with the legacy, explicitly false control attribute."""
import sys
from pathlib import Path
from acquire import sha
from tail19_search import offline,authorize,assigned,run

SEAL='ed93c9a3e70f6b5400a7b12f902fa3c1fa883159f8e2b98edad386a84e3f7273'
SEQUENCE='ecc30c02d957b70f14265db663a63b2e671bee0e09986ea396416829825df025'


def main(digest):
    sys.addaudithook(offline)
    assert digest==SEAL and sha(Path('sequence_k2.cpp').read_bytes())==SEQUENCE
    authorize(digest)
    count=0
    for e,(r,v)in assigned().items():
        if r.role=='positive_control':
            assert bool(r.control)
        else:
            assert r.role=='discovery' and v.role=='discovery' and not hasattr(r,'control')
            r.control=False
            count+=1
    assert count==145
    run()


if __name__=='__main__':main(sys.argv[1])
