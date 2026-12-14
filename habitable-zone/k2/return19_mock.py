"""Mock all 42 FITS streams from random numbers. No K2 C19 data or network."""
import io,sys
from astropy.io import fits
from coherent_data import offline
from return19_test import CASES,family,judge,draws,encoded,pin,shape,NOMINAL,sha,np
from return19_data import inputs,extract,COLUMNS,DEST
from return19_score import CAD,NSTEP


def stream(entry,sg=1):
    rng=np.random.default_rng(entry.epic+31033)
    k=np.arange(-1,356)
    t=NOMINAL[0]+(k+.5)*CAD+np.sin(k/80.)*.00005
    f=1.e6+np.sin(1.43*t)*760.+rng.normal(0.,450.,len(t))
    if entry.epic in CASES:
        c,d,r,p=np.median(draws(entry.epic),axis=0)
        f-=sg*p*shape(t-c,d,r)
    x=(k%12-5.5)/12.
    y=rng.normal(0.,.032,len(k))
    q=np.zeros(len(k),int)
    q[k%14==7]=1048576;q[k%32==12]|=262144
    z=[k+167743,t,f+1700.*x,np.full_like(t,440.),f+8300.*x+3500.*x*x,q,x,y]
    columns=[fits.Column(name=col,format='J' if a.dtype.kind=='i' else 'D',array=a)
             for col,a in zip(COLUMNS,z,strict=True)]
    p=fits.PrimaryHDU()
    p.header.update(KEPLERID=entry.epic,CAMPAIGN=19,CHANNEL=entry.channel19)
    h=fits.BinTableHDU.from_columns(columns)
    h.header.update(TIMESYS='TDB',BJDREFI=2454833)
    b=io.BytesIO()
    fits.HDUList([p,h]).writeto(b)
    data=extract(b.getvalue(),entry)
    assert np.array_equal(data['CADENCENO'],np.arange(167743,168098))
    return data


def main():
    sys.addaudithook(offline)
    roster=inputs()
    fake={row.epic:stream(row)for row in roster.itertuples()}
    yes,controls,paired,grid=family(roster,fake)
    assert len(grid)==(40+8)*NSTEP and len(paired)==80 and len(controls)==40
    report={'inputs':'Synthetic FITS only, entirely fabricated, no measured C19 values.',
            'passed_reader':len(fake),'controls':len(controls),'injections':len(paired),
            'phase_rows':len(grid),'mocks':{}}
    for row in roster[roster.role=='test'].itertuples():
        e=row.epic
        pool=np.array([[a,b]for host,epic,label,i,a,b in grid if host==e and epic!=e])
        pool=pool.reshape(-1,NSTEP,2).transpose(0,2,1)
        rows=[r for r in controls if r['host']==e]
        block={}
        for sg in (1,-1,0):
            res=yes[str(e)] if sg==1 else judge(e,stream(row,sg=sg),draws(e),rows,pool)[0]
            z=res['methods']['PDC']
            block[str(sg)]=dict(score=z['score'],opposite=z['rise'],z=z['z'],trial_rank=res['trial_rank'],
                single_removal=res['primary_event']['worst'],outcome=res['outcome'],gates=res['gates'])
            print('synthetic',e,sg,block[str(sg)],flush=True)
            if sg<1:assert res['outcome']!='recovery'
        report['mocks'][str(e)]=block
    pin(DEST/'mock.json',encoded(report))


if __name__=='__main__':main()
