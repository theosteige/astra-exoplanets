"""Control shifts using exactly the same discovery exposures as the main search."""
from gi_wide import *
def run():
    vis,targets=full();tt_fit.read_cache=use;out=[]
    events=gzrows(W/'events.csv.gz');inverse=gzrows(W/'inverted.csv.gz')
    results=read(W/'fits.csv')
    for t,objs in targets.items():
        pieces=[x for y in tt_fit.get_group(t,vis)if (x:=clean(*y))is not None]
        for r in objs:
            if int(r['primary'])==0:continue
            row=next(z for z in results if z['id']==r['id'])
            for phase in [0.,-.31,.31]:
                v=dict(r);v['epoch_bjd']=float(r['epoch_bjd'])+phase*float(r['period'])
                cache=trials(v,pieces)
                def one(sign):
                    if phase==0.:
                        c=events if sign==1 else inverse
                        return [a for a in c if a['id']==r['id']]
                    return analyze(v,pieces,sign,cache)[1]
                x,y=one(1),one(-1)
                a=[z for z in x if int(z['strict'])];b=[z for z in y if int(z['strict'])]
                dist=[min([abs(float(q['tt_bjd'])-float(z['tt_bjd']))*MIN/float(row['width'])for q in x]or[1.e6])for z in b]if float(row['width'])>0 else []
                out.append(dict(id=r['id'],name=r['name'],phase=phase,events=len(cache)//2,strict_dim=len(a),strict_bright=len(b),bright_near_dim=sum(.40<d<2.50 for d in dist),phase_trials=sum(z.profiles for (n,sign),vs in cache.items()if sign==1 for z in vs)))
    write(W/'shifted.csv',out)
    for shift in [0.,-.31,.31]:
        print('shift',shift,[sum(r[k]for r in out if r['phase']==shift)for k in ['events','strict_dim','strict_bright','bright_near_dim','phase_trials']],flush=True)
if __name__=='__main__':run()
