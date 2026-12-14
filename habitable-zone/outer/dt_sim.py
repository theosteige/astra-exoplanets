"""End-to-end sensitivity control through the unmodified ranking and promotion code."""
from dt_search import *
def run():
    out=[]
    for sign in (1,-1):
        d=study(synthetic(sign*4.5),True,127)
        for track in TRACK:
            q=next(r for r in d['peaks']if r['track']==track and r['rank']==1)
            u=next(r for r in d['admission']if r['track']==track and r['rank']==1)
            if abs(q['P']-24.675)>.04 or q['Q']<5.:raise ValueError('recovery')
            out.append(dict(track=track,sign=sign,P=q['P'],amp=q['amp'],msini=q['msini'],phi=q['phase'],Q=q['Q'],p=q['p_max'],expected=q['expected'],primary=u['primary'],secondary=u['exploratory'],fail=u['fail']))
    return out
if __name__=='__main__':
    rows=run();exact(U/'injected.csv',rows)
    for r in rows:print(r['track'],r['sign'],r['P'],r['primary'],r['secondary'],r['fail'])
