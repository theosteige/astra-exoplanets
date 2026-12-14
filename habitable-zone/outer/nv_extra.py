"""Repeat the same claim inventory for targets added by the VizieR search."""
import nv_claims as c
from nv_base import *
def run():
    c.D=D/'more';c.D.mkdir(exist_ok=True)
    c.PRELIM=('TOI-2443','Ross 176','HD 235088','TOI-1807')
    p=c.D/'guard_priority.csv';p.write_bytes((D/'guard_priority.csv').read_bytes())
    c.run()
if __name__=='__main__':run()
