from acquire import *
# Selected before running the new period search. Never use sectors reserved by the main survey.
from search import EXCLUDE as excluded
targets=[92226327,443823169,102734241,332657786,166184428,75878355,356016119,150151262,261257684,388804061,173103335,447061717,286813592,4070275,34986694]
stars,g=loadplan()
g=g[g.discovery&g.tic.isin(targets)&(g.method=='2min')]
assert not set(g.tic)&excluded
for r in g.itertuples(index=False):
 print(r.tic,r.sector,get_one(r),flush=True)
