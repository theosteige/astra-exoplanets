"""Read the approved southern DP identifiers from their nested metadata dictionaries."""
from nr_time import allowed,raw,dig,NT,key
import nr_history
def identifier(val):
    if isinstance(val,dict):
        val=val['dp_id']
    if not isinstance(val,str):raise ValueError('unrecognized product ID')
    return key(val)
def run(h):
    allowed(h);nr_history.key=identifier;nr_history.scan(h)
if __name__=='__main__':
    import sys
    run(sys.argv[1])
