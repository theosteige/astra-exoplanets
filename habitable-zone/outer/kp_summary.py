"""Summarize signed metadata and the single calibration schema. No internet access."""
from kp_cal_3 import *
import kp_screen
CAL3='a44b51622aa82848115bc7c52c4be3ed4003c6521245cfb152c8b6b399ce828e'
def raw(path):
    return json.loads(path.read_bytes())
def audit():
    k=verified(CAL3);cal=raw(P/'calibration_3.json')
    assert cal['lock']==CAL3 and cal['koaid']==k
    assert cal['product']['sha256']=='eba02fb64999b44d92e718ae5d44068b09ef502d3c8f06d39942145125934756'
    assert cal['product']['nbytes']==4461120 and len(cal['structure']['identity_check'])==6 and all(cal['structure']['identity_check'].values())
    assert {'CCFBJD','CAL RV','RV','RV error','SKY RV'}<=set(cal['schema']['rvfields'])
    q=authorized_rows(COVER);flags=defaultdict(dict)
    for r in q:
        lab=r['id'];j=r['rank'];k=r['koaid']
        x=raw(P/'coverage'/(lab+'_'+str(j)+'.json'))
        assert x['coverage_lock']==COVER and x['summary']['matched']==[k] and x['table_status']==200 and x['summary']['nrows']==1
        assert x['lev2']==int('lev2'in x['summary']['flags'] and any(REDUCED in a['routes']and a['exact']for y in x['summary']['controls']for a in y['links']))
        flags[lab][j]=x['lev2']
    assert set(flags)=={'k01','k02','k03','k04','k05','k06'}
    meta=raw(P/'recent.json')
    assert dig(P/'recent.csv')==meta['extracted'] and meta['sample_count']==138
    recent=read(P/'recent.csv');assert len(recent)==48 and max(int(x['nights'])for x in recent)==17
    return flags
def emit():
    flags=audit()
    info=[];trials=read(P/'phase.csv.gz');ranges=[]
    for r in authorized(META)[1:]:
        key=r['id'];a,t,ok,g,n,w=obs(r)
        probe=flags[key];assert len(probe)==3
        dawn=2460775.5
        j=int(np.sum(w>=dawn))
        recent=sum(int(x['nights'])for x in read(P/'recent.csv')if x['targname']==r['label'])
        info.append(dict(id=key,host=r['host'],observations=len(t),groups=len(n),pre20250410=int(np.sum(w<dawn)),post20250410=j,recent_dates=recent,
                    first_lev2=probe[0],middle_lev2=probe[1],last_lev2=probe[2]))
        z=[x for x in trials if x['id']==key];assert len(z)==1401
        p=np.array([num(x['period'])for x in z])
        good=np.flatnonzero([x['clear10']=='1'for x in z])
        for block in np.split(good,np.flatnonzero(np.diff(good)>1)+1):
            if not len(block):continue
            ranges.append(dict(id=key,host=r['host'],source='all raw dates, hypothetical L2',n=len(block),p_min=p[block[0]],p_max=p[block[-1]]))
    write(P/'summary.csv',info);write(P/'islands.csv',ranges)
    assert sum(x['first_lev2']+x['middle_lev2']for x in info)==0 and sum(x['last_lev2']for x in info)==4
    print('PASS 18 availability probes, four L2 links, three calibration probes, one public calibration schema')
if __name__=='__main__':emit()
