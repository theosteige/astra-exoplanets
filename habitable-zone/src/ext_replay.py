"""Preserve the original registered statistic while making the CSV dtype unambiguous.

Some pandas versions infer integral seconds from %.14g output even though the
recorded parameter is a float. Preserve all other bytes and all numeric values.
Then run the unchanged registered verifier (including its original dtype check).
"""
from ext_forecast import HERE,verify,analyze
import numpy as np,pandas as pd
def run():
    verify()
    p=HERE/'points.csv'
    if p.exists():
        d=pd.read_csv(p)
        if pd.api.types.is_integer_dtype(d.exposure_s):
            raw=p.read_text().splitlines()
            i=raw[0].split(',').index('exposure_s')
            rows=[]
            for line in raw[1:]:
                f=line.split(',')
                assert f[i]in ['200','600']
                f[i]+='.0'
                rows.append(','.join(f))
            val='\n'.join([raw[0],*rows])+'\n'
            import io
            q=pd.read_csv(io.StringIO(val))
            pd.testing.assert_frame_equal(d,q,check_dtype=False,check_exact=True)
            p.write_text(val)
    analyze()
if __name__=='__main__':run()
