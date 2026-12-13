"""Prioritized second pass of the sparse period search. Mirror both signs."""
from wide_rank import *
def select(tag):
    b=pd.read_parquet(RR/'B.parquet')
    a=pd.read_parquet(RR/'A.parquet')
    # A vs B independent slices except for completion flags.
    if tag=='B':b=b[~b.tic.isin(a.tic)]
    if tag in ('B','C'):
        x=choose(b,8.25,3)
        x=x[((x.n3>=3)|(x.score>9.96)|(x.n5>=2)&(x.opp<8.0))&(x.rguess<15.)]
        x=x.assign(pick=x.score+.77*(x.nsec3>=3)+.5*(x.n3>=3)+.54*(x.tce<2)+.33*x.weak.clip(upper=6.)-1.8*(x.rguess>9.0)-.53*x.opp.clip(upper=12))
    elif tag=='D':
        x=choose(b,6.8,3)
        x=x[(x.n3>=3)&(x.opp<9.5)&(x.dr.between(.4,1.55))&(x.rguess<12.)]
        x=x.assign(pick=x.score+.33*x.weak.clip(upper=6.))
    else:raise ValueError(tag)
    x=x.sort_values('pick',ascending=False)
    print('selected',tag,len(x),x.tic.nunique(),x['sign'].value_counts().to_dict(),flush=True)
    return x
if __name__=='__main__':
    tag=sys.argv[1];x=select(tag)
    run(x,int(sys.argv[2]),tag)

