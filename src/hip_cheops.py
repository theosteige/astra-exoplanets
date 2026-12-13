"""Fetch only public CHEOPS photometry via DACE, with visit IDs. No private credentials."""
from hip_other import *
from dace_query.dace import DaceClass
from dace_query.cheops.cheops import CheopsClass
def public():return CheopsClass(dace_instance=DaceClass(dace_rc_config_path=Path('ref/anonymous')))
def curves(ap='default'):
    name=P/('cheops_'+ap+'.csv.gz')
    if name.exists():return pd.read_csv(name)
    db=public()
    for target in ['TOI266','HIP8152','TOI-266']:
        try:
            q=db.get_lightcurve(target=target,aperture=ap,output_format='pandas')
            print(ap,target,q.shape,q.columns.to_list()[:45],flush=True)
            if len(q)>3:
                v=q.to_csv(index=False).encode()
                save(name,gzip.compress(v))
                save(name.with_suffix('.gz.json'),json.dumps(dict(aperture=ap,target=target,time=time.time(),query='DACE get_lightcurve',sha256=sha(v)),indent=1).encode())
                return q
        except Exception as e:print(str(e)[:198],flush=True)
if __name__=='__main__':
    q=curves()
    if q is not None:print(q.head(2).iloc[:,:11].to_string(index=False))
