"""Post-selection diagnostic on previously released sector 58 exposure IDs only.
Re-read exact source files from the discovery ledger and compare cadence numbers.
"""
from revisit_data import *
from scipy.stats import spearmanr
U=HERE/'systematics'
TC=2898.50278
TI=374029463
SEC=58
EXTRA=['SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']
def receive(tic):
    x,v,c=verify();name=v[tic][SEC]
    expected=next(h for h,*_ in load(tic)if h['SECTOR']==SEC)
    assert (expected['CAMERA'],expected['CCD'])==(2,1)
    a,m=read(tic,SEC,name,extra=EXTRA,expected=expected['sha256'])
    aa=pd.DataFrame(a)
    return aa,{k:m[k] for k in ['TICID','SECTOR','CAMERA','CCD','RA_OBJ','DEC_OBJ','TESSMAG','filename','sha256','url']}
def run():
    U.mkdir(exist_ok=True,parents=True)
    ids=[374029463,258680351,54469098,378981776]
    rows=[];receipts=[];cuts=[]
    for tic in ids:
        a,m=receive(tic)
        if tic==TI:
            center=int(a.loc[(a.TIME-TC).abs().idxmin(),'CADENCENO'])
        k=a.CADENCENO-center
        reduced=a[a.QUALITY.eq(0)&k.abs().le(400)].copy()
        reduced['tic']=tic;reduced['delta']=reduced.CADENCENO-center
        f=reduced.delta.abs().le(9)
        flank=reduced.delta.abs().between(28,105)
        use=reduced.delta.abs().le(100)
        vals=dict(tic=tic,tmag=m['TESSMAG'],center=center,n=int(f.sum()),n_out=int(flank.sum()))
        receipts.append(m)
        assert f.sum()>=18 and flank.sum()>=120
        for name in ['SAP_FLUX','PDCSAP_FLUX']+EXTRA:
            y=reduced[name].to_numpy('d')
            base=np.median(y[flank])
            fac=-1.e6/base if name.endswith('_FLUX')else 1 if name=='SAP_BKG'else 1.e3
            b=(y-base)*fac
            vals[name]=np.median(b[f])
            vals[name+'_mad']=1.4826*np.median(abs(b[flank]))
            if name.startswith('POS_'):
                vals['rank_vs_raw_'+name]=spearmanr(y[use],reduced.SAP_FLUX[use]).statistic
        vals['kmin']=int(reduced.loc[reduced.SAP_FLUX.idxmin(),'delta'])
        vals['kmed']=float(np.median(reduced.TIME[f]))
        rows.append(vals)
        cuts.append(reduced)
    v=pd.concat(cuts,ignore_index=True)
    assert np.all(v.groupby('tic').delta.count()>=500)
    # Direct empirical comparison at matched cadence number. Each control is
    # separated by at least two 40 min windows. No significance claim.
    q=v.pivot(index='delta',columns='tic',values='SAP_FLUX').sort_index()
    stats=[]
    for shift in range(-380,381):
        yy=q.loc[shift-9:shift+9]
        if len(yy.dropna(subset=ids[:2]))<18:continue
        z=1.e6*(1.-yy.median()/q.median())
        stats.append([shift,*z.loc[ids]])
    x=pd.DataFrame(stats,columns=['shift']+ids)
    for i in ids:
        rows[ids.index(i)]['rank_core']=int(1+(x[i]>x.loc[x['shift']==0,i].iloc[0]).sum())
        rows[ids.index(i)]['templates']=len(x)
    out=pd.DataFrame(rows)
    print(out[['tic','n','SAP_FLUX','PDCSAP_FLUX','POS_CORR1','POS_CORR2','MOM_CENTR1','kmin','rank_core','templates']].round(2).to_string(index=False))
    out.to_csv(U/'s58.csv',index=False,float_format='%.11g')
    v.to_csv(U/'s58_excerpt.csv.gz',index=False,compression={'method':'gzip','mtime':0},float_format='%.12g')
    (U/'s58_metadata.json').write_text(json.dumps(dict(input_lock=LOCK,files=receipts,center=center,btjd=TC),indent=1)+'\n')
if __name__=='__main__':run()
