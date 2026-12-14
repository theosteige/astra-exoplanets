"""Same-channel tie check using only the original C5 discoveries and public directions."""
import sys,numpy as np,pandas as pd,K2fov
from K2fov import fields
from fill_ensemble import HERE,heads,A,read,emit,sha,product,offline,N,profile,TC,CAD,TARGET
from imaged_access import save


def run():
    sys.addaudithook(offline)
    a,b=heads()
    f=fields.getKeplerFov(5)
    ch,x,y=f.getChannelColRowList(a.ra.to_numpy(),a.dec.to_numpy())
    measured=a.channel.notna()
    assert measured.sum()==685 and (a.channel[measured]==ch[measured]).all()
    a['channel']=np.asarray(ch).astype(int);a['x']=x;a['y']=y
    match=A/'k2ticxmatch_20210831.csv.gz'
    assert sha(match.read_bytes())=='b45566820464f76e2f8a02be9f67088663c57c7661c5591cf41dc9fe1ce59ffc'
    r,=[r for df in pd.read_csv(match,chunksize=50000,dtype=str)for r in df[df.epic=='211732823'].itertuples()]
    c,j,k=f.getChannelColRow(float(r.ra),float(r.dec))
    assert c==44 and not (a.epic==r.epic).any()
    g=a[a.channel.isin((53,44))].copy()
    assert int(g[g.epic.eq(TARGET)].iloc[0].channel)==53
    out=[];controls=[]
    for row in g.itertuples():
        data,_=product(row,'sff')
        z,d,n=profile(data['TIME'],data['sff'])
        q=dict(epic=row.epic,channel=row.channel,x=row.x,y=row.y,mag=row.mag,deg=row.distance_deg)
        for offset in (-1,0,1,2):
            index=2900+offset
            out.append(dict(**q,offset=offset,z=z[index],ppm=d[index],n=int(n[index])))
        if row.epic!=TARGET:controls.append((row.channel,z))
    w=pd.DataFrame(out);summary=[]
    for channel in [53,44]:
        v=np.array([z for ch,z in controls if ch==channel])
        for offset in (-1,0,1,2):
            i=2900+offset
            n=np.isfinite(v).sum(axis=0)
            eligible=(n>=.65*len(v))&(abs(np.arange(N)-i)>=10)
            for sg in (1,-1):
                rate=np.sum(sg*v>=3.,axis=0)/np.maximum(n,1)
                p=np.nanmedian(sg*v,axis=0)
                summary.append(dict(channel=channel,dir=sg,offset=offset,comparisons=len(v),n=n[i],n3=sum(sg*v[:,i]>=3.),
                    n5=sum(sg*v[:,i]>=5.),median=p[i],reference=sum(eligible),ge=sum(eligible&(rate>=rate[i])),
                    median_ge=sum(eligible&(p>=p[i]))))
    s=pd.DataFrame(summary)
    print(s[s.offset.isin((0,1))].to_string(index=False))
    emit(HERE/'channels.csv',w)
    emit(HERE/'channel_epoch.csv',s)
    save(HERE/'fov.json',dict(version=K2fov.__version__,tic_file_sha=sha(match.read_bytes()),catalogue_evaluation=685,
        separate_direction_only=dict(epic=r.epic,tid=r.tid,ra=r.ra,dec=r.dec,channel=int(c),x=float(j),y=float(k))))


if __name__=='__main__':run()
