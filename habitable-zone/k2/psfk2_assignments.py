"""Associate the C5 PSFK2 source lists with actual archived filenames."""
import gzip
import json
import re
from catalog_superstamps import LEDGER,ROOT,OUT,fetch,save,pin,sha


def main():
    refs=json.loads((OUT/'sources.json').read_bytes())
    for field in ('m44','m67'):
        key='manifest_'+field
        b=fetch(key,ROOT+f'psfk2/download_scripts/hlsp_psfk2_k2_lightcurve_{field}_kepler_v1_bulk-dl.sh')
        ids={(int(k),int(z))for k,z in re.findall(rb'lightcurve_m[0-9]+-ch-(\d+)-id-(\d+)_kepler_v1_llc.fits',b)}
        assert len(ids)>1000
        text=[]
        for q in (['m44']if field=='m44'else ['m67-c13','m67-c14']):
            src='psfk2_'+q
            meta=refs[src]
            b=fetch(src,meta['url'])
            assert sha(b)==meta['sha256']
            positions=gzip.decompress((OUT/(src+'.txt.gz')).read_bytes()).splitlines()
            rows=[s.split()for s in b.splitlines()if s.strip()and not s.startswith(b'#')]
            assert len(positions)==len(rows)
            for s,pos in zip(rows,positions):
                assert b' '.join(s[:2])==pos
                if field=='m44':
                    channel,id0,j,h,k=int(s[13]),int(s[12]),s[6],s[7],s[8]
                else:
                    channel,id0,j,h,k=int(q[-2:]),int(s[10]),s[7],s[8],s[9]
                if (channel,id0)in ids:
                    text.append(b' '.join([pos,str(channel).encode(),str(id0).encode(),j,h,k]))
        print(field,'files',len(ids),'catalogued',len(text),flush=True)
        save(key,b'\n'.join(text)+b'\n')
    pin(OUT/'psf_sources.json',(json.dumps(LEDGER,indent=2)+'\n').encode())


if __name__=='__main__':main()
