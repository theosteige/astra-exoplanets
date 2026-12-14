"""A metadata-only Gaia DR4 audit of two sight lines. Default scope is identifiers and sky parameters."""
import sys
import static_nss_bulk as b
TARGETS={'gl445':1129149723913123456,'toi2120':513299860904522752}
b.SOURCES.update(TARGETS)
if __name__=='__main__':
    assert __debug__
    for k in sys.argv[2:] or list(TARGETS):
        assert k in TARGETS
        if sys.argv[1]=='run':b.tabulate(k,[*b.NSS,b.PARENT,'GaiaSource'])
        elif sys.argv[1]=='verify':b.validate(k)
        else:raise ValueError(sys.argv[1])
