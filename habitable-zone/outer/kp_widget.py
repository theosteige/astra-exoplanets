"""Static KOA search UI component names and setup. No linked metadata or downloads requested."""
from kp_table_spec import *
def summaries(tab):
    src=[];out=[]
    for s in tab.find_all('script'):
        if s.get('src'):
            p=urlparse(s['src'])
            if p.netloc in ('koa.ipac.caltech.edu','')and re.fullmatch(r'[/_.A-Za-z0-9-]{1,92}\.js',p.path):src.append(p.path)
            continue
        text=s.get_text()
        if not re.search('webServiceURL|[iI]ce[Tt]ab|search[tT]able|query[tT]able|tblfile',text):continue
        for raw in text.splitlines():
            ln=raw.strip()
            if not ln or ln.startswith('//'):continue
            # Keep variable identifiers only, never dynamic field contents.
            ln=re.sub(r''''[^']*'|"[^"]*"''','"...',ln)
            if not re.fullmatch(r'[-_= :a-zA-Z0-9.()"<>/;+,{}\[\]]{1,144}',ln)or re.search(r'\d{4}|[a-zA-Z0-9]{26}',ln):continue
            out.append(ln)
    return dict(scripts=src,names=out[:80])
def run():
    k=authorize(LISTCODE)[0]
    f=P/'forms/widget.json';assert not f.exists()
    with requests.Session()as s:d,tab=public_form(s,k)
    d.update(listing=LISTCODE,widget=summaries(tab));jwrite(f,d);print(d['widget'])
if __name__=='__main__':run()
