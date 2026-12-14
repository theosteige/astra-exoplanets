"""Compare static AllWISE catalog centroids to Gaia DR4 without opening images."""
from pathlib import Path
from scipy.spatial import cKDTree
import pandas as pd
import numpy as np
import json,sys
from host_blends import fields,identify,associate,position,projection
from host_fields import roster,group,STEP,OUT
from host_inventory import DEST,pin,sha
import gzip

AUX=Path("design/host_infrared")

def store(name,df):
    b=df.to_csv(index=False,float_format="%.12g",lineterminator="\n").encode()
    pin(AUX/(name+".csv.gz"),gzip.compress(b,mtime=0))


def infrared(available=False):
    origins=roster()
    frames=[]
    for j in range(0,len(origins),STEP):
        try:x=group('wise',j,origins.iloc[j:j+STEP],False)
        except FileNotFoundError:
            if not available:raise
            break
        frames.append(x)
    wise=pd.concat(frames,ignore_index=True).rename(columns={'_q':'index_query','_r':'sep_query'})
    if not available:
        # A direct IRSA query replaces the sole empty VizieR field.
        from host_ir_crosscheck import run as verify_irsa
        verify_irsa(False)
        assert set(origins.epic)-set(wise.epic)=={'249609932'}
        x=pd.read_csv(AUX/'irsa_249609932.csv',dtype={'cc_flags':str,'ph_qual':str})
        x=x.rename(columns=dict(designation='AllWISE',ra='RAJ2000',dec='DEJ2000',w1mpro='W1mag',
            w2mpro='W2mag',w1sigmpro='e_W1mag',w2sigmpro='e_W2mag',cc_flags='ccf',ph_qual='qph',ext_flg='ex'))
        x['epic']='249609932';x['index_query']=-1
        a=origins[origins.epic=='249609932'].iloc[0]
        x['sep_query']=np.hypot(*projection(x.RAJ2000,x.DEJ2000,a.ra,a.dec))
        wise=pd.concat([wise,x],ignore_index=True)
    tmp=wise.merge(origins[['epic','ra','dec']],on='epic',how='left',validate='many_to_one')
    d=np.hypot(*projection(tmp.RAJ2000,tmp.DEJ2000,tmp.ra,tmp.dec))
    assert d.max()<66.02 and abs(d-tmp.sep_query).max()<.01
    assert not wise.duplicated(['epic','AllWISE']).any()
    return wise


def pair(g,w):
    x,y=projection(g.ra10,g.dec10,g.ra10.iloc[0],g.dec10.iloc[0])
    a,b=projection(w.RAJ2000,w.DEJ2000,g.ra10.iloc[0],g.dec10.iloc[0])
    t=cKDTree(np.column_stack([x,y]));pos=np.column_stack([a,b])
    dis,rows=t.query(pos,k=2,workers=1)
    key=rows[:,0]
    assert g.primary.sum()==1
    ref=g[g.primary].iloc[0]
    u,v=projection(w.RAJ2000,w.DEJ2000,ref.ra10,ref.dec10)
    w=w.copy()
    w['sep10']=np.hypot(u,v)
    w['sep_match']=dis[:,0]
    w['second']=dis[:,1]
    w['link']=np.where(dis[:,0]>2.,'no_match',np.where(dis[:,1]<2.,'ambiguous','nearest'))
    for field in ['source_id','primary','phot_g_mean_mag','min_tess','proxy_ppm','consistent_motion',
                  'pm_delta','par_delta','ref_matched','missing_pm','bp_rp','phot_rp_mean_mag','ref_source_id']:
        w[field]=g.iloc[key][field].to_numpy()
    w['is_host']=(w.link!='no_match')&w.primary
    w['host_g']=ref.phot_g_mean_mag
    w['host_rp']=ref.phot_rp_mean_mag
    w['host_W2']=w.loc[w.is_host].sort_values('sep_match').W2mag.iloc[0]if w.is_host.any()else np.nan
    w['Gaia_in_beam']=t.query_ball_point(pos,6.4,return_length=True)
    return w


def compare(cat,q):
    q=q.copy();q['ra10'],q['dec10']=position(q.ra,q.dec,q.pmra,q.pmdec,-7.)
    by_id=dict(tuple(q.groupby('epic',sort=False)))
    w=pd.concat([pair(by_id[e],f)for e,f in cat.groupby('epic',sort=False)],ignore_index=True)
    w['W12']=w.W1mag-w.W2mag
    w['eW12']=np.hypot(w.e_W1mag,w.e_W2mag)
    w['G_W2']=(w.phot_g_mean_mag-w.W2mag).where(w.link!='no_match')
    w['dW2']=w.W2mag-w.host_W2
    w['dRP']=(w.phot_rp_mean_mag-w.host_rp).where(w.link!='no_match')
    w['equal_RP_ppm']=1.e6/(1.+10.**(.4*w.dRP))
    w['reliable']=(w.qph.str.match('^[AB][AB]')&w.ccf.str.startswith('00')&(w.ex==0)&(w.eW12<.25))
    w['red']=w.reliable&((w.W12>.35)|(w.G_W2>5.))
    w['red_distinct']=w.red&~w.is_host&(w.sep10>6.4)
    w['red_high']=w.red_distinct&((w.W12-2.*w.eW12>.35)|(w.G_W2>5.5))
    w['motion_candidate']=w.red_distinct&w.consistent_motion&(w.link=='nearest')
    # Do not attach Gaia properties to infrared-only objects in the release.
    for k in ['source_id','primary','phot_g_mean_mag','min_tess','proxy_ppm','consistent_motion',
              'pm_delta','par_delta','missing_pm','bp_rp','phot_rp_mean_mag']:
        w[k]=w[k].where(w.link!='no_match')
    return w


def merge_ucd(w):
    u=pd.read_csv(DEST/'espucd_links.csv.gz',dtype={'epic':str,'source_id':str,'ref_source_id':str})
    x=w[w.source_id.notna()].sort_values('sep_match').drop_duplicates(['epic','source_id'])
    rest=['AllWISE','link','sep10','sep_match','dRP','equal_RP_ppm','W12','eW12','G_W2','dW2',
          'Gaia_in_beam','qph','ccf','red_distinct','reliable','motion_candidate']
    return u.merge(x[['epic','source_id',*rest]],how='left',validate='one_to_one',on=['epic','source_id'])


def main(available=False):
    c=infrared(available)
    z,cat=fields();h=identify(z,cat)
    q=associate(h,cat)
    w=compare(c,q)
    u=merge_ucd(w)
    print('WISE rows',len(w),'fields',w.epic.nunique(),'hosts',w[w.is_host].epic.nunique(),
          'strict red',sum(w.red_high),'red with common motion',sum(w.motion_candidate),flush=True)
    for ix in [21.,42.,66.]:
        y=w[w.red_distinct&(w.sep10<ix)]
        print(ix,'distinct red detections',len(y),'hosts affected',y.epic.nunique(),
              'without Gaia match',(y.link=='no_match').sum(),'one Gaia in beam',(y.Gaia_in_beam==1).sum(),flush=True)
    print(u[u.consistent_motion&~u.primary][['epic','AllWISE','sep_match','dW2','W12','G_W2','dRP',
              'equal_RP_ppm','Gaia_in_beam','qph','ccf']].round(3).to_string(index=False),flush=True)
    if available:return
    stable=pd.read_csv(DEST/'neighborhood.csv.gz',dtype={'epic':str,'tid':str,'ref_source_id':str})
    assert stable.epic.equals(h.epic) and stable.ref_source_id.equals(h.ref_source_id)
    out=stable[['epic','tid','imaged','two_min','ref_source_id','ref_matched','min_tess','min_k2','n21','n21_bright','n21_unknown']].copy()
    groups={'allwise':w,'host_ir':w[w.is_host],'espucd':u[~u.primary],
        'esp_motion':u[u.consistent_motion&~u.primary],'motion_candidate':w[w.motion_candidate]}
    for ix in [21,42,66]:
        y=w[w.red_distinct&(w.sep10<ix)]
        groups['red'+str(ix)]=y
        groups['red_no_ID'+str(ix)]=y[y.link=='no_match']
        groups['strict_red'+str(ix)]=y[y.red_high]
    for name,g in groups.items():out[name]=out.epic.map(g.groupby('epic').size()).fillna(0).astype(int)
    store('wise_ucd',u);store('infrared_flags',out)
    store('infrared_neighbors',w[w.red|w.is_host|w.motion_candidate])
    store('infrared_motion',w[w.motion_candidate])
    receipts=sorted(OUT.glob('wise_*.tsv.json'));assert len(receipts)==11
    spec={str(p):sha(p.read_bytes())for p in receipts}
    pin(AUX/'wise_checksums.json',(json.dumps(spec,indent=2)+'\n').encode())


if __name__=='__main__':main('--preview'in sys.argv)
