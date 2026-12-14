"""Public community-candidate status and claim notes only; no time or file fields."""
from co_known import *
def run():
    meta=json.loads((C/'public/claims.json').read_bytes())['HD190248']
    d,b=get(meta['url']);a=json.loads(b);fields=['ctoi','discovery','candname','cdisp','tdisp','paper','cnotes','ctag']
    out=[{k:(str(x[k])if k=='ctoi'else re.sub(r'\d{4,}\.\d+','[epoch]',str(x.get(k,''))))for k in fields}for x in a['ctois']]
    if len(out)!=1 or out[0]['ctoi']!='TIC 409891396.01':raise ValueError('prior report changed')
    f=C/'public/ctoi_checked.json';assert not f.exists();jwrite(f,dict(d,ctois=out));print(out)
if __name__=='__main__':run()
