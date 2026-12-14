"""Repair the missing local_n argument in the retrospective diagnostic. No selection or numerical change."""
import math,gd_tess as g
_original=g.challenge
def challenge(vs,q,events):
    q['local_n']=len(events)
    return _original(vs,q,events)
if __name__=='__main__':
    g.math=math
    g.challenge=challenge
    g.rerun()
