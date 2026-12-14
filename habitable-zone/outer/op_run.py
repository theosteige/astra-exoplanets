"""Execute exactly the prespecified D search, retaining every scheduled diagnostic and negative result."""
from op_screen import *
def name(k):
    return k+('.csv.gz'if k in ('nightly','nulls','aliases','transfer','rivals','indicators','seasons','stress')else'.csv')
def analyze(first,second):
    data=load(first,second)
    store,logs,quality=reduce(data);rows=screen(store);rows.update(nightly=logs,quality=quality)
    if len(rows['nulls'])!=5*NDRAW or len(rows['planet_b'])!=24 or len(rows['peaks'])!=24:raise ValueError('output scope')
    return rows
def main():
    if RESULT.exists():raise ValueError('previous science')
    first,second=sys.argv[1:];data=analyze(first,second)
    RESULT.mkdir()
    for key,rows in data.items():
        if rows:write(RESULT/name(key),rows)
    for x in data['verdict']:print(x['track'],x['rank'],x['P'],x['Q'],x['m'],x['p_adjusted'],x['failure'])
    print('PASS',len(data),len(data['verdict']),sum(x['pass_all']for x in data['verdict']),flush=True)
if __name__=='__main__':
    def offline(e,args):
        if e in ('socket.connect','socket.bind','socket.getaddrinfo','socket.sendto','socket.sendmsg'):raise RuntimeError('offline')
    sys.addaudithook(offline);main()
