"""Independent supplementary TESSCut pass for visits never available in QLP."""
from mixed_series import *
from mix_pixels import acquire,materialize,PIX
HERE=REPORT/'mixed12'
REG=HERE/'cuts.json'
def plan():
    t=verify('mixed12');rows=[]
    for ti in t:
        a,h,d=check(int(ti))
        for m in json.loads((d/'test/inputs.json').read_bytes()):
            if not m.get('missing'):continue
            assert m['missing']==404
            [v]=[job for job in a['jobs']if job['role']=='reserved'and job['product']=='qlp'and job['sector']==m['SECTOR']]
            assert v['url']==m['url']and not (PIX/ti/f"{v['sector']}.fits").exists()
            rows.append(v)
    assert len(rows)==1 and rows[0]["tic"]==365455747 and rows[0]["sector"]==76
    dump(REG,dict(utc=stamp(),jobs=rows,design='Supplementary test of the one HTTP 404 gap only. Use the original sealed dimming and brightening clocks once each on the previously unseen missing sector. Apertures of radius 1.55 and 2.35 pixels, annular sky beyond 4 pixels, nominal quality only. Same off-phase scaling and gates as mixed12. No merger with the initial trial. Missing or off-chip windows are unscored.',
                  files={str(p.relative_to(ROOT)):sha(p)for p in [HERE/'series.json',HERE/'scores.csv',script('mix_pixels'),script('mixed12_cuts')]}))
    REG.with_suffix('.sha256').write_text(sha(REG)+'  cuts.json\n')
    print(sha(REG))
def run():
    t=verify('mixed12');r=json.loads(REG.read_bytes())
    assert sha(REG)==REG.with_suffix('.sha256').read_text().split()[0]
    for k,h in r['files'].items():assert sha(ROOT/k)==h
    rows=[];results=[];ctrl=[];meas=[]
    for v in r['jobs']:
        i=v['tic'];assert str(i) in t
        a,h,d=check(i)
        assert v in a['jobs'] and v['role']=='reserved'
        m=acquire(v)
        assert m['start']>r['utc']
        ti,y,exp,w=materialize(v)
        ix,iy=np.indices((15,15));rad=np.hypot(ix-m['y'],iy-m['x'])
        sky=np.nanmedian(y[:,rad>4.],axis=1)
        def phot(radius):
            f=rad<radius
            return np.sum(y[:,f],axis=1,dtype='d')-sky*np.sum(f)
        p,s=phot(1.55),phot(2.35)
        ok=np.isfinite(p+s)&(p>0)&(s>0)
        meta=dict(m,SECTOR=m['sector'],kind='TESSCut',step=round(exp*86400),nret=int(ok.sum()))
        rows.append(meta);data=[(meta,ti[ok],p[ok],s[ok],np.full(ok.sum(),exp*86400.))]
        sp=spec(data)
        for f in a['predictions']:
            lab=f['tag']
            scores,ev=tested(sp,f)
            q={s0['beam']:s0 for s0 in scores}
            rec=dict(tic=i,sector=v['sector'],label=lab,status='uncovered')
            meas.extend(dict(tic=i,sector=v['sector'],label=lab,**k)for k in ev)
            if 'p'in q:
                piv=q['p']
                post=posterior(data,pd.read_csv(ROOT/f['draws']).to_numpy(),2)
                val=[]
                for e in shift_scores(sp,f):
                    ctrl.append(dict(tic=i,label=lab,**e))
                    if .44<=(piv['err']/e['err'])**2<=2.30 and e['n']>=.5*piv['n']:val.append(e['z'])
                z=np.asarray(val);scale=max(1.,mad(z))if len(z)>5 else 10.
                pp=(1+sum(z>=piv['z']))/(1+len(z));pn=(1+sum(-z>=piv['z']))/(1+len(z))
                ss=q.get('s',{}).get('z',0.)
                stable=piv['n']==1 or piv['drop']>=1.
                adjusted=piv['z']/scale
                passed=(len(z)>=100 and max(pp,pn)<=.01 and adjusted>=4 and piv['log_ratio']>=4 and (post['log_ratio']or 0.)>=3 and ss>=2 and stable)
                rec.update(status='pass'if passed else'fail',z=piv['z'],secondary_z=ss,n=piv['n'],adjusted=adjusted,nshift=len(z),pplus=pp,pminus=pn,marginal=post['log_ratio'],fixed=piv['log_ratio'])
            results.append(rec);print(rec,flush=True)
    dump(HERE/'cuts_receipts.json',rows)
    for k,obj in [('scores',results),('control',ctrl),('events',meas)]:pd.DataFrame(obj).to_csv(HERE/f'cuts_{k}.csv',index=False)
if __name__=='__main__':{'plan':plan,'run':run}[sys.argv[1]]()
