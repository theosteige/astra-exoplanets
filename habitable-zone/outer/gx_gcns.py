"""GCNS catalogue-only candidate census. No epoch, flux series or archive measurements."""
from gx_schema import *
from hx_match import fieldlist,columns,pa,pq,SP,vec,hz,cKDTree
import pandas as pd
def census():
    safe();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    fields='source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak gcns_prob wd_prob name_2mass j_m_2mass k_m_2mass k_msig_2mass'.split()
    fp=H.parent/'data/derived/gcns.parquet'
    g=pq.read_table(fp,columns=fields,use_threads=False).to_pandas()
    mk=g.k_m_2mass+5*np.log10(g.parallax/100.);R=1.9515-.3520*mk+.01680*mk**2
    color=g.phot_g_mean_mag-g.k_m_2mass;jk=g.j_m_2mass-g.k_m_2mass
    base=(g.parallax>=10.)&(g.gcns_prob>=.5)&(g.wd_prob<.1)&(g.ruwe<1.4)&(g.ipd_frac_multi_peak<=2)&(g.k_msig_2mass<.1)&(mk<10.5)&(R<=.18)
    priority=base&((g.phot_g_mean_mag<17.)|((g.phot_g_mean_mag<17.5)&(R<=.13)))
    keep=priority&(color>3.4)&(color<7.0)&(jk>.60)&(jk<1.40)&(g.parallax_over_error>=20. if 'parallax_over_error'in g else g.parallax/g.parallax_error>=20.)&np.isfinite(g.pmra+g.pmdec)&(abs(g.dec)<89.95)
    v=g[keep].copy();v['mk']=mk[keep];v['radius']=R[keep];v['gk']=color[keep];v['jk']=jk[keep]
    s=read(SP/'sequence.csv');v['teff']=np.interp(v.mk,[num(r['mk'])for r in s],[num(r['teff'])for r in s])
    v['mass']=10.**np.polynomial.polynomial.polyval(v.mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])
    v['in_temp_range']=v.teff>=2600.
    v[['pin','prun','pmax','pout']]=np.vstack([hz(r.radius,r.mass,max(2600.,r.teff))for r in v.itertuples()])
    v['depth16']=1.e6*(1.6*.0091577/v.radius)**2;v['depth25']=1.e6*(2.5*.0091577/v.radius)**2
    idx=H/'data/index/local.parquet';tab=pq.read_table(idx,columns=['tic','source_id','n','tmag'],filters=[('source_id','in',v.source_id.tolist())],use_threads=False).to_pylist()
    labels=defaultdict(list)
    for row in tab:labels[row['source_id']].append(row)
    v['tic']=[' '.join(str(r['tic'])for r in labels[k])for k in v.source_id]
    v['n_2m']=[max((int(r['n'])for r in labels[k]),default=0)for k in v.source_id]
    v['tmag']=[min((num(r['tmag'])for r in labels[k]),default=np.nan)for k in v.source_id]
    v=v.rename(columns={'ra':'ra16','dec':'dec16','phot_g_mean_mag':'G','phot_rp_mean_mag':'rp','name_2mass':'tm','ipd_frac_multi_peak':'ipd'})
    s=Path('../ffi2/metadata/eligible.csv.gz');join=fieldlist(s,['source_id','rad'])
    prior={int(t['source_id'])for t in join};v['eligible_ffi2']=v.source_id.isin(prior)
    v=v.sort_values(['G','source_id']);a=v.to_dict('records');label='gcns.csv.gz';write(U/label,a)
    q={str(m):dict(total=int((base&(g.phot_g_mean_mag<m)).sum()),without_ffi2=int((base&(g.phot_g_mean_mag<m)&~g.source_id.isin(prior)).sum()),selected=int((v.G<m).sum()),selected_ffi2=int(((v.G<m)&v.eligible_ffi2).sum()))for m in (13,14,15,16,17,18)}
    print('GCNS',len(g),'base',base.sum(),'priority',priority.sum(),'selected',len(a));print(q)
    print('2-minute, nominal Teff',sum(v.n_2m>0),v.in_temp_range.sum(),np.median(v.pin),np.median(v.pout))
    jwrite(U/'gcns.json',dict(utc=now(),gcns=len(g),fields=fields,stellar=dig(SP/'sequence.csv'),ffi2=dig(s),base=int(base.sum()),priority=int(priority.sum()),counts=q,n=len(a),selected=dig(U/label)))
if __name__=='__main__':census()
