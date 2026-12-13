"""Prepare the complete trial inventory, then stop. Fetch only with the returned lock digest."""
import sys
from pathlib import Path
import late_lock as ll
def prepare():
 import late_rank,late_records,late_public,late_alias
 assert not ll.H.exists() and not (ll.Q/'freeze.json').exists()
 sys.argv.append('--save');late_rank.finish();late_records.run();late_public.run();late_alias.run()
 ll.freeze()
def observe(expected):
 ll.setup()
 assert ll.lb.sig(ll.lb.LOCK)==expected
 print('verified',expected,ll.lb.verify()['utc'],flush=True)
 ll.test.get()
 ll.scorer.run()
 import late_controls,late_power
 late_controls.run();late_power.run()
if __name__=='__main__':
 if sys.argv[1]=='prepare':prepare()
 elif sys.argv[1]=='observe':observe(sys.argv[2])
 else:raise SystemExit('Specify prepare or observe SHA256')
