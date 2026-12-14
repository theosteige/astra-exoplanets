"""Time-independent TIC static list batches after larger request timed out."""
from co_match import *
def run():
    p=C/'small';p.mkdir(exist_ok=True);a=pre()
    for i in range(0,len(a),8):
        f=p/(str(i)+'.csv');m=f.with_suffix('.json')
        if m.exists():
            if f.exists():continue
            return
        info,rows=query(a[i:i+8])
        if rows:write(f,rows);info.update(extracted=dig(f))
        jwrite(m,info);print(i,len(rows),info.get('status'),info.get('error'),flush=True)
        if not rows:break
        time.sleep(1.5)
if __name__=='__main__':run()
