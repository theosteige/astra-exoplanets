"""Top-level search widget names. No volatile identifiers, no navigation."""
from kp_shapes import *
def name(a):
    s=a.get('name','')
    return s if re.fullmatch(r'[A-Za-z_0-9]{1,26}',s)and not re.search(r'\d{4}',s)else '-'
def layout(tab,k):
    out={}
    forms=[]
    for f in tab.find_all('form'):
        c=[]
        for a in f.find_all(['input','button','select']):
            t=a.get('type',a.name)
            x=dict(tag=a.name,type=t,name=name(a),checked=a.has_attr('checked'),disabled=a.has_attr('disabled'))
            if t in ('checkbox','submit','radio','button'):x['label']=a.get('value','')if re.fullmatch('[A-Za-z0-9 _()-]{1,36}',a.get('value',''))else '-'
            c.append(x)
        forms.append(dict(name=name(f),method=f.get('method'),action=shape(f.get('action',''),k),inputs=c))
    out.update(forms=forms,iframes=[shape(a.get('src',''),k)for a in tab.find_all(['iframe','frame','script'])if a.get('src')])
    out['paths']=sorted(set(re.findall(r'/cgi-bin/[a-zA-Z0-9_-]+/[a-zA-Z0-9_-]+',str(tab))))
    out['links']=sorted(set(v[:60]for v in [a.get('href','')for a in tab.find_all('a')]if re.fullmatch('/?([a-zA-Z]+/)*[a-zA-Z_-]+(\\.html)?(#[a-zA-Z_0-9-]+)?',v)))
    out['context']={}
    for label in [k,'Lev2','Level 2','Science Ready']:
        y=tab.find(string=lambda s:s and label.lower()in s.lower())
        if not y:continue
        tree=[p.name for p in y.parents]
        out['context'][label]=[tree, len(y),shape(y,k),len(list(y.parent.find_all('a')))]
    return out
def run():
    ids=authorize(LISTCODE)
    f=P/'forms/layout.json';assert not f.exists()
    k=ids[0]
    with requests.Session()as s:d,tab=public_form(s,k)
    d.update(listing=LISTCODE,layout=layout(tab,k));jwrite(f,d)
    for key,v in d['layout'].items():
        if key=='forms':
            for form in v:print(form['name'],form['action']['routes'],form['method'],[(x['name'],x['type'],x.get('label',''))for x in form['inputs']])
        elif key!='iframes':print(key,v)
        else:print('script declarations',len(v))
if __name__=='__main__':run()
