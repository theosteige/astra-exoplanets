"""Early public alias and claim-only inventory. No file or epoch-level access."""
from qr_prior import *
import tt_public,tt_reports
def run():
    base=Q/'public';base.mkdir(exist_ok=True)
    path=base/'claims.json';data=json.loads(path.read_bytes())if path.exists()else {}
    stars={r['host']:r for r in read(Q/'hosts.csv')if r['host']in TARGETS}
    for k,h in stars.items():
        if k in data:continue
        tic=h['tic'].split()[-1]
        try:z=tt_public.project(tic)
        except Exception as exc:print(k,type(exc).__name__,flush=True);continue
        data[k]=z;jwrite(path,data)
        print(k,z['source'],z['tois'],z['ctois'],[v['per']for v in z['planet_parameters']][:6],flush=True)
        time.sleep(1.1)
    aliases=[]
    for k,h in stars.items():
        names={k,*data.get(k,{}).get('host','').split(', ')}
        aliases.extend(dict(tic=h['tic'].split()[-1],name=n)for n in sorted(names)if n)
    write(base/'objects.csv',aliases)
    tt_reports.V=base
    if not(base/'reports.json').exists():tt_reports.run()
if __name__=='__main__':run()
