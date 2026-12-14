"""Nonadaptive test of the TESS-first search, with sector-wise phase rotations."""
from mt_hold import *
from mx_filter import clip_prior,ffi_segment
from me_filter import NROT,accum,outcome,setup,segment
from me_experiment import group,rank,report
def evaluate(forecasts,byid,files,loader,prior,cal=False):
    events=[];saved={};masks=[];rot=np.zeros(NROT)
    for t,rs in sorted(byid.items()):
        size=1 if cal else 1+NROT
        q={r['which']:accum(size)for r in rs}
        for r in files[t]:
            m,x=loader(r);keep=clip_prior(x[0],prior[t])if not cal else np.ones(len(x[0]),bool)
            b=setup(*(v[keep]for v in x));method=r['method']
            masks.append(dict(tic=t,sector=r['sector'],product=method,role=r['role'],original=len(keep),nmask=int(sum(~keep)),remaining=int(sum(keep))))
            if b is None:continue
            fn=segment if method=='2min'else ffi_segment
            ev=fn(b,m,rs,q,permute=not cal)
            for v in ev:
                if method=='tars':
                    # This product has no separate aperture statistic. Do
                    # not present the same data twice as corroboration.
                    v.update(s_z=0.,s_d=0.,s_w=0.)
                v['product']=method
            events.extend(ev)
        for k,a in q.items():
            z=outcome(a)
            if not cal:
                np.maximum(rot,z[1:],out=rot);saved[k]=(z[0],rank(z[0],z[1:]))
            else:saved[k]=(z[0],1.)
    return events,saved,masks,rot
def known():
    controls=[r for r in getcsv('derived/forecast.csv')if r['role']=='retrospective']
    files=group([r for r in readcsv(MT/'files.csv')if r['role']=='calibration'])
    ev,results,masks,rot=evaluate(controls,group(controls),files,unpack,defaultdict(list),True)
    by=group(ev,'which');out=[]
    for x in controls:
        k=x['which'];out.append(report(x,by[k],*results[k],rot,369))
    if any(x['status']!='calibration recovered'for x in out):raise ValueError('known signals missed')
    return out,ev,masks
def test(code):
    _,rows=validate(code);missing=readcsv(TEST/'missing.csv')
    valid={(r['tic'],r['sector']):r for r in readcsv(TEST/'receipt.csv.gz')}
    use=[r for r in rows if (r['tic'],r['sector'])in valid]
    if len(rows)!=len(use)+len(missing)or not use:raise ValueError('inventory')
    q=readcsv(MT/'forecast.csv')
    assert len(q)==143 and len(set(x['which']for x in q))==143
    if set(group(use))-set(group(q)):raise ValueError('unexpected target')
    for r in use:
        meta=json.loads(held(r).with_suffix('.json').read_bytes())
        if meta['archive_sha256']!=valid[r['tic'],r['sector']]['archive_sha256']:raise ValueError('changed archive')
    ctr,evc,mc=known();prior=group(getcsv('derived/tces.csv'))
    for r in getcsv('known_mask.csv'):
        prior[r['tic']].append(dict(period=r['period'],time0bt=float(r['epoch'])-2457000.,duration=r['duration']))
    ev,res,masks,null=evaluate(q,group(q),group(use),stored,prior)
    old=np.frombuffer(gzip.decompress((M/'extra_test/combined.f8.gz').read_bytes()),dtype='<f8');assert len(old)==NROT
    total=np.maximum(old,null)
    indexed=group(ev,'which');out=[]
    for x in q:
        k=x['which'];item=report(x,indexed[k],*res[k],total,369)
        item['within_p']=rank(res[k][0],null)
        out.append(item)
    oldtable=[]
    for d in ['test','extra_test']:
        for r in getcsv(d+'/outcomes.csv'):
            if r['role']!='prospective':continue
            oldtable.append(dict(which=r['which'],bonf_p=min(1.,369.*float(r['raw_p'])),family_p=rank(float(r['statistic']),total)))
    assert len(oldtable)==226
    dump('test/events.csv.gz',ev+evc);dump('test/masks.csv',masks+mc)
    dump('test/outcomes.csv',out);dump('test/calibration.csv',ctr);dump('test/earlier.csv',oldtable)
    for n,a in [('within',null),('combined',total)]:put(TEST/(n+'.f8.gz'),gzip.compress(a.astype('<f8').tobytes(),mtime=0))
    print('outcomes',Counter((x['sign'],x['status'])for x in out),'controls',[(x['obj'],round(x['z'],2))for x in ctr],flush=True)
    for sign in ['1','-1']:
        for x in sorted([v for v in out if v['sign']==sign],key=lambda a:-a['z'])[:9]:
            print(sign,x['which'],x['tic'],x['status'],x['n'],x['n3'],round(x['z'],3),round(x['sap_z'],2),round(x['depth_ratio'],3),x['bonf_p'],x['family_p'],flush=True)
if __name__=='__main__':test(sys.argv[1])
