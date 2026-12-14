"""Run the registered search with a shared-machine network courtesy delay."""
import sys,time
from triplet_search import run
import triplet_data as src
original=src.session
def delayed():
    time.sleep(1.6)
    return original()
if __name__=='__main__':
    src.session=delayed
    run(sys.argv[1],'--retrieve'in sys.argv)
