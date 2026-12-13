"""Post-test alternate-ephemeris check for the four published long-baseline controls."""
from pathlib import Path
import deep_control,late_lock
def run():
 late_lock.setup()
 assert late_lock.D==Path('late')and late_lock.H==Path('late/heldout')
 assert (late_lock.H/'tests_scored.csv').is_file()
 deep_control.setup=late_lock.setup;deep_control.D=late_lock.D
 deep_control.run()
if __name__=='__main__':run()
