"""Fixed joint family of CARMENES and historical HIRES searches. No prospective data reader."""
from dt_tests import *
def synthetic(amplitude=5.4):
    a=roles();g=np.random.default_rng(70445);data={'carm':[],'cls':[]}
    for z in a:
        tag=z['tag']
        if tag=='SP':continue
        t=z['jd'];vis=tag=='DR1';u=g.normal(size=12)
        y=amplitude*np.cos(2*np.pi*(t-ZP)/24.675+.452)+6.1*np.sin(2*np.pi*(t-ZP)/CYCLE)+u[0]*(1.5 if vis else 2.5)
        d={k:u[i+1]for i,k in enumerate(AUX[tag])}
        if vis:data['carm'].append(dict(d,bjd=t,a_rv=y,rv=y+.4*u[-1],err_a_rv=1.2,err_rv=1.1,spec_flag='0'))
        else:data['cls'].append(dict(d,BJD=t,Inst=tag[-1],RVel=y,e_RVel=1.5))
    return data
def study(data,demonstration=False,repeat=35):
    frames,stats,rows=nightly(data);g={k:trial(frames,k)for k in TRACK}
    extra={};confirmed=True
    if not demonstration:extra,confirmed=signed_control()
    maxima=nulls(g,repeat if demonstration else N);ordered=[];tables=defaultdict(list)
    for track in TRACK:
        q=g[track];a=q.a
        if not np.array_equal(q.f,frequencies(a)):raise ValueError('grid')
        rev=score(q,-a.r)
        if not np.allclose(rev,score(q),rtol=1.e-10,atol=1.e-12):raise ValueError('sign invariance')
        for pk in peaks(q,track):
            p=pk['P'];z=tails(maxima,pk['grid_Q']);pk.update(z,**post_select(a,pk))
            ordered.append(pk)
            if pk['rank']>4:continue
            h,out=evaluate(frames,pk,confirmed)
            identity=dict(track=track,rank=pk['rank'],period=p)
            for k,v in out.items():tables[k].extend(dict(**identity,**entry)for entry in v)
            tables['admission'].append(dict(**identity,**h))
    # One proposal per track among four maxima, primary before secondary. An independent test would need a new seal.
    selected=[]
    for track in TRACK:
        promo=[z for z in tables['admission']if z['track']==track and (z['primary']or z['exploratory'])]
        if promo:selected.append(min(promo,key=lambda v:(1-v['primary'],v['rank'])))
    for z in tables['admission']:z['promote']=int(any(z is r for r in selected))
    return {k:v for k,v in dict(**extra,stats=stats,nightly=rows,maxima=maxima,peaks=ordered,**tables).items()if v}
def rehearse():
    d=study(synthetic(),True);q=[v for v in d['peaks']if v['rank']==1];assert len(q)==2
    for v in q:
        if abs(v['P']-24.675)>.04 or v['Q']<5.:raise ValueError('rehearsal')
    return dict(selection=q,scores=[r for r in d['admission']if r['rank']==1],nightlen=len(d['nightly']),tests=len(d['maxima']))
def run():
    if sys.argv[1]=='synthetic':
        res=rehearse();print([(v['track'],v['P'],v['Q'])for v in res['selection']])
        f=U/'rehearsal.json'
        if not f.exists():jwrite(f,res)
        return
    if sys.argv[1]!='run':raise ValueError('scope')
    v=opened(sys.argv[2])
    if RESULT.exists():raise ValueError('no overwrite')
    d=study(v);RESULT.mkdir()
    for k,rows in d.items():write(RESULT/(k+('.csv.gz'if k in ('nightly','deletions','maxima')else'.csv')),rows)
    print('PASS',len(d),'tables',len(d['maxima']),'null draws')
    for r in d['peaks']:
        if r['rank']<=2:print(r['track'],r['rank'],*[round(float(r[k]),4)for k in ('P','Q','msini','p_max','expected')])
    print('promoted',sum(r['promote']for r in d['admission']))
if __name__=='__main__':run()
