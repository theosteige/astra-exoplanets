"""Rolling band audit. Read prior FCOR/SFF discovery traces plus PDC time and status only."""
from types import SimpleNamespace as NS
import json,gzip
from nearby_catalog import pin
import numpy as np,pandas as pd
from anchored_catalog import G,FOCAL,CONTROL,read,permitted,verify
from anchored_model import match
from returnpair_predict import ROOT,ANCHOR,data,emit
from pdc import disk,PLAN
from acquire import sha
from search import CAD
from joint import shape
from deep_kernel import baseline,scale
from anchored_model import projection
OPT=131072;MASK=262144
BAND=ROOT/'band'
def load(use_snapshot=True):
    source=BAND/'paired_status.json.gz'
    cached=json.loads(gzip.decompress(source.read_bytes()))if source.exists()and use_snapshot else {}
    saved={}
    peers=pd.read_csv(G/'comparisons.csv').query('chosen and same_channel')
    links={(r.target,r.campaign):r.epic for r in peers.itertuples()}
    want={(e,c)for e,c in permitted()if e in CONTROL|set(FOCAL)}|{(e,c)for (k,c),e in links.items()}
    assert len(want)==12 and want.issubset(permitted())
    ledger=pd.read_csv('design/pdc_inputs.csv').rename(columns={'code':'campaign'}).set_index(['epic','campaign'])
    receipt=[];allcases={};a=[]
    for e,c in sorted(want):
        assert c in (5,18)
        ref=ledger.loc[e,c];p,j=disk(e,c)
        k=read(e,c);key=str(e)+'_'+str(c)
        thash=sha(np.asarray(k.t,dtype='<f8').tobytes())
        if cached:
            item=cached[key];assert item['time_sha']==thash
            z=np.array(item['status'],dtype=int);dt=np.zeros(len(z))
            assert len(z)==len(k.t)and item['receipt']['sha256']==ref.sha256
            receipt.append(item['receipt'])
        else:
            meta=json.loads(j.read_bytes())
            assert sha(p.read_bytes())==meta['npz']and meta['lock']==PLAN and meta['sha256']==ref.sha256
            assert meta['camp']==c and meta['epic']==e and meta['channel']==ref.channel
            receipt.append(dict(epic=e,campaign=c,channel=int(ref.channel),sha256=ref.sha256,source=meta['url'],npz=meta['npz'],utc=meta['utc']))
            with np.load(p,allow_pickle=False)as d:
                t=d['TIME'].astype(float);q=d['SAP_QUALITY'].astype(int)
            use=np.isfinite(t)
            assert len(t)==ref.n and np.all(np.diff(t[use])>0)
            t,q=t[use],q[use]
            i,dt=match(k.t,t);assert np.max(abs(dt))==0.
            z=q[i]
        saved[key]=dict(receipt=receipt[-1],time_sha=thash,status=z.tolist())
        allcases[e,c]=NS(raw=k,q=z,channel=ref.channel)
        a.append(dict(epic=e,campaign=c,channel=ref.channel,usable=len(z),max_dt=np.max(abs(dt)),pdc_optimal=int(((z&OPT)>0).sum()),
             pdc_mask=int(((z&MASK)>0).sum()),everest_optimal=int(((k.flag&OPT)>0).sum()),everest_mask=int(((k.flag&MASK)>0).sum()),
             different_opt=int((((z^k.flag)&OPT)>0).sum()),different_mask=int((((z^k.flag)&MASK)>0).sum())))
    pin(source,gzip.compress((json.dumps(saved,sort_keys=True)+"\n").encode(),mtime=0))
    for (e,c),subject in allcases.items():
        if (e,c)not in links:subject.peer=None;continue
        peer=allcases[links[e,c],c]
        assert peer.channel==subject.channel
        i,dt=match(subject.raw.t,peer.raw.t)
        subject.peer=np.where(abs(dt)<.30*CAD,peer.q[i],-1)
    return allcases,pd.DataFrame(receipt,columns='epic campaign channel sha256 source npz utc'.split()),pd.DataFrame(a)
def evaluate_node(a,q,index):
    # For mask comparisons, keep the same deterministic local window center
    # and duration. Marginalize a local linear baseline on the retained data.
    r=a.raw
    t=r.t
    p=q.period
    e=q.epoch+q.period*index/33.
    rows=[];S=shape
    for j in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
        tc=e+j*p
        lo,hi=np.searchsorted(t,[tc-max(.207,3.8*q.duration),tc+max(.207,3.8*q.duration)])
        x=t[lo:hi]-tc;h0=S(x,q.duration,.135)
        if not len(h0)or h0.sum()<.1:continue
        core=h0>=.10;W=h0**2;Wsum=W.sum()
        z=a.q[lo:hi]
        peer=a.peer[lo:hi]if a.peer is not None else np.full(len(x),-1)
        bad=(z&OPT)!=0;outer=(z&MASK)!=0;near=((peer&OPT)>0)&(peer>=0)
        masks=dict(all=np.ones(len(x),bool),optimal=~bad,full=~(bad|outer),peer=~(bad|near))
        parts={}
        for key,keep in masks.items():
            c=x[keep];h=h0[keep];u=core[keep]
            coverage=h.sum()*CAD/(.865*q.duration)
            accepted=coverage>=.52 and u.sum()>=2 and min(sum(c<-.75*q.duration),sum(c>.75*q.duration))>=3
            info=0.;response=0.
            if accepted:
                K=projection(c,a.noise,.085,1)
                A=K@h
                info=h@A
                response=-A@a.y[lo:hi][keep]
            parts[key]=(info,response)
            rows.append(dict(key=q.key,epic=q.epic,index=index,campaign=r.c,cycle=j,center=tc,mode=key,
                depth_in=q.depth,sign=q.sign,raw_points=len(x),retained=len(c),core=int(u.sum()),accepted=bool(accepted),
                bad_power=W@bad/Wsum,full_power=W@outer/Wsum,peer_power=W@near/Wsum if np.any(peer>=0)else np.nan,
                coverage=coverage,info=info,response=response,z=response/np.sqrt(info)if info else np.nan))
    return rows

def aggregate(key,g):
    A=g['info'].to_numpy();B=g.response.to_numpy();i=A>0;A=A[i];B=B[i]
    previous=g.depth_in.iloc[0]
    n=int(i.sum());std=1./np.sqrt(sum(A))if n else np.nan
    base=B.sum()*std if n else np.nan
    return dict(key=key[0],epic=g.epic.iloc[0],index=key[1],mode=key[2],source_depth=previous,sign=g.sign.iloc[0],
      n=n,n5=sum(i&g.campaign.eq(5)),n18=sum(i&g.campaign.eq(18)),measured=base*std,error=std,z=base,
      expected=previous/std if n else 0.,strength=previous*1.e-6 if n else np.nan,
      dimming_z=base+previous/std if n else np.nan,brightening_z=-base+previous/std if n else np.nan,
      measured_dip=base*std+previous if n else np.nan,measured_rise=-base*std+previous if n else np.nan,
      max_info=np.max(A)/A.sum()if n else np.nan,optimal_fraction=np.mean(g.bad_power),mask_fraction=np.mean(g.full_power))
def main():
    verify(ANCHOR)
    cases,archives,flags=load()
    for (e,c),s in cases.items():
        s.y=s.raw.f
        s.noise=scale(s.raw.t,s.y)
    q,t,_,_,_=data()
    book=q[q.key.isin(t[(t.accepted)&(t.sign==t.expected)].key)]
    assert len(book)==14
    rows=[]
    for r in book.itertuples():
        for (e,c),s in cases.items():
            if e!=r.epic:continue
            for j in range(33 if r.role in {'primary','control'}else 1):rows.extend(evaluate_node(s,r,j))
    events=pd.DataFrame(rows)
    aggregation=pd.DataFrame([aggregate(k,g)for k,g in events.groupby(['key','index','mode'])])
    signed=[]
    for (key,mode),v in aggregation[aggregation['index']>0].groupby(['key','mode']):
        signed.append(dict(key=key,mode=mode,draws=len(v),covered_two=int(v.n.ge(2).sum()),
               expected=float(v.expected.median()),lost_all=int(v.n.eq(0).sum()),median_windows=float(v.n.median()),
               n_dimming_35=int((v.n.ge(2)&v.dimming_z.ge(3.5)).sum()),n_bright_35=int((v.n.ge(2)&v.brightening_z.ge(3.5)).sum())))
    for name,g in [('metadata.csv',archives),('flags.csv',flags),('events.csv.gz',events),('summaries.csv.gz',aggregation),('mirror.csv',pd.DataFrame(signed))]:emit(BAND/name,g)
    print(flags[flags.epic.isin(FOCAL)].to_string(index=False))
    print(aggregation[(aggregation['index']==0)&aggregation['mode'].isin(['all','optimal'])][['key','mode','n5','n18','z','measured','expected','optimal_fraction']].round(3).to_string(index=False))
    print(pd.DataFrame(signed).query('key.str.startswith("21")',engine='python').round(3).to_string(index=False))
if __name__=='__main__':main()
