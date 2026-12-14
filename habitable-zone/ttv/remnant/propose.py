"""Records remaining groups for static vetting, all observations closed."""
from inventory import *
def main():
 z=read(D/'opportunities.csv.gz');r={v['KIC']:v for v in read(T/'interior/all_host_metadata.csv.gz')}
 chosen='6036286 5364071 9787239 8282651 8216763 9458266 9411412 10917043 9941066 6020753 9114614 8423344'.split()
 cand=[v for v in z if v['KIC']in chosen]
 assert len(cand)==len(chosen)
 assert not any(v['KIC']in assigned()or r[v['KIC']]['excluded']!='False'for v in cand)
 cols='KIC name ra dec kp R M Pmin Pmax imaged nbr prior_flags nconf nanchor periods D H coverage13 coverage16 coverage23 z13 z16 z23 all many low isotropic'.split()
 output('proposal.csv',[dict({k:v[k]for k in cols},tm=r[v['KIC']]['tm_designation'])for v in cand])
 output('pairs.csv',[dict(r[v['KIC']],telescopes=v['imaged'])for v in cand])
 print(hashlib.sha256((D/'proposal.csv').read_bytes()).hexdigest())
 print(len(cand),'pilots across',len(z),'nominal',sum(float(v['all'])for v in cand),'low', sum(float(v['low'])for v in cand),'iso',sum(float(v['isotropic'])for v in cand))
 for v in cand:print(v['KIC'],v['name'],v['nconf'],v['nanchor'],v['imaged'],v['prior_flags'])
if __name__=='__main__':main()
