"""Identify public search-table parameter names from the top-level anonymous search form only."""
from kp_layout import *
ICE='/cgi-bin/IceTable/nph-iceTbl'
def classify_table(tab,k):
    rec=[]
    for ln in str(tab).splitlines():
        if ICE not in ln:continue
        # Remove every HTML/JS string, all query values and transient strings.
        shape_text=re.sub(r'''["'](.*?)["']''',lambda m:'"ICE"'if ICE in m[1]else '"..."',ln.strip())
        if not re.fullmatch(r'[-_ a-zA-Z0-9.()"=<>/;+,\[\]]{1,160}',shape_text)or re.search(r'\d{4}|[a-zA-Z0-9]{23}',shape_text):shape_text='omitted'
        rec.append(dict(fmt=shape_text,keys=sorted(set(re.findall(r'[?&]([a-zA-Z0-9_]{1,23})=',ln))),query=shape(ln,k)))
    return rec
def run():
    k=authorize(LISTCODE)[0]
    f=P/'forms/structure.json';assert not f.exists()
    with requests.Session()as s:d,tab=public_form(s,k)
    d.update(listing=LISTCODE,structure=classify_table(tab,k));jwrite(f,d);print(d['structure'])
if __name__=='__main__':run()
