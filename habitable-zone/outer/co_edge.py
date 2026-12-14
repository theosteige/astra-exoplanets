"""Local ζ Tuc lower-bound sensitivity only. Does a hot-side extension clip a larger alias?"""
from co_aliases import *
def run():
    rows=getdata();out=[]
    for pipe in ('primary','DRS','native','lenient'):
        s=series(rows,'c00',pipe);x,p=fitcycle(s,features(s))
        for desc,y in [('historical',features(s)),('after',np.c_[x,signal(s.t,p)])]:
            a=build(s,y);q=np.arange(200.,320.,.05);z=grid(a,q);k=z.gain.argmax()
            out.append(dict(pipe=pipe,test=desc,n=len(q),lo=min(q),hi=max(q),inner=s.star['inner'],alt=s.star['inner_alt'],**point(a,q[k])))
    write(C/'edge.csv',out)
if __name__=='__main__':run()
