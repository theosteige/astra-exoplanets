"""Restore the 36 assigned PDC discovery files, plus two FCOR and two SFF files."""
import argparse
from coherent187 import E,SEAL,authorize,receipts,load,frame,sha
from coherent187_register import permit


def restore():
    count=0
    for key in receipts():
        assert key[1]in(5,18)
        load(*key)
        count+=1
    assert count==36
    assert all(len(frame(c))>2000 for c in (5,18))
    print('Verified',count,'C5/C18 PDC receipts and both target FCOR/SFF pairs')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('digest')
    parser.add_argument('--restore',action='store_true',help='Permit downloading missing discovery receipts')
    args=parser.parse_args()
    permit(args.digest,online=args.restore)
    restore()
