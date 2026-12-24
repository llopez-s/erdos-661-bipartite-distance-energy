"""Finite checks for the two manuscripts. Use python -I -S -B check.py."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from pathlib import Path
import itertools
import runpy


if not __debug__:
    raise SystemExit("Run without -O so that all assertions are enabled.")

ROOT = Path(__file__).resolve().parent
PAPERS = {
    "Bipartite-energy-v13.tex": "c6ba11094247a75f1e03c02fee0d0e7adeb8d101a1bccf17a5e90298904e2119",
    "Bipartite-energy-v13.pdf": "f17fd32639f33ddda90e1baa1e849f8e485d296e22f61f509598821f711c7cad",
    "One-view.tex": "173049b60141056c6121bdf049ed73832ce5a1619cb782475127ea70e3d01edb",
    "One-view.pdf": "eee2d7ac07bb25003d225e07ef3a576b9dac4ec11dba6d86f5b1ab6d1b25b764",
}


def check_files():
    for name, digest in PAPERS.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise SystemExit("Unexpected manuscript file: " + name)
    print("PASS: four manuscript files match the recorded SHA-256 digests.")


def cone():
    """Exponents in base A>1; a maximum approximates a sum within a factor two.
    x=log_A M, z=log_A a0, k=log_A K. Remove the process if there are no blocks.
    Each test is affine on its stated triangle/prism, hence the vertex checks.
    """
    K0=(F(0),F(0)); K1=(F(3,23),F(0));K2=(F(1),F(1,6))
    v1=(K1,(F(1),F(0)),K2)
    v2=(K0,K1,K2,(F(0),F(1,2)))
    N=0;R=0
    for z,(sign,V) in itertools.product((F(0),F(1,2)),enumerate((v1,v2))):
        for x,k in V:
            d=x-1
            a1=d*F(21,40);a2=k+x/3-F(1,2)
            a=(a1,a2)[sign]
            assert a==max(a1,a2) and a<=0
            m=1+z;n=2-z
            B=x-a;H=-d*F(9,20);h0=n+a-k
            assert z-1<=a-k<=d/2
            assert 3*a>=3*k+x-n and B+n-2*h0<=-k
            assert B-1<=F(19,40)*d and H+B<=1+d/40
            assert 2*a1-d==d/20 and 2*a2-d==2*k-x/3
            assert d+(n-h0)/3<=k/3+F(3,10)*d+a
            assert x-h0<=a-2*k and x-m<=d
            assert B+z<=n
            assert all(p<=a1 for p in (d,-2*H,-F(5,4)*H,d/6-H,-n/3-H/3))
            assert 3*d/4-a<=9*d/40
            assert 2*B-d/4+2*m-2*k-2-(a+m+n)<=-2*k+7*d/40
            N+=1
    for z,t in ((F(0),F(0)),(F(1,2),F(0)),(F(1,2),F(1,2))):
        m=1+z;n=2-z;r=3*t/2
        k=1+t;u=m-r;v=n-r;b=k-r
        assert r<=m and b-(u+v)/3==t/2 and b-n/2==(z-t)/2>=0
        assert k+2*r+3*(u+v)/2-b/2==5-t/4
        assert 2*m+2*(n-b)==4+t<=5-t
        assert 2*m+3*n/2-b/2<=5-t/4
        R+=1
    print('Exact affine exponent checks:',N,'section 2-5 corner evaluations,',R,'section 17 corners.')


def colors():
    count=trials=overlap=0
    for points in [
        [(i,0,0)for i in range(-2,4)],
        [(s*(i==0),s*(i==1),s*(i==2)) for s in (-1,1) for i in range(3)],
        [(0,0,0),(1,0,0),(0,1,0),(0,0,1),(2,0,0),(1,1,1)]]:
        S=range(len(points));C=range(1<<len(S))
        # The same point-pair distances and subset membership recur in every
        # counter. Prepare them once; still enumerate every ordered pair.
        distances = [[sum((a-b)**2 for a,b in zip(u,v)) for v in points]
                     for u in points]
        members = [tuple(i for i in S if mask>>i&1) for mask in C]

        def groups(x,y):
            return Counter(distances[i][j] for i in members[x] for j in members[y])
        data={(x,y):groups(x,y) for x in C for y in C}
        energies = {pair: sum(k*k for k in counter.values())
                    for pair, counter in data.items()}
        for (x,y),full in data.items():
            if not x or not y:continue
            count+=1;overlap+=bool(x&y)
            assert full[0]==(x&y).bit_count()
            assert sum(full.values())==x.bit_count()*y.bit_count()
            obs=Counter();e2=0
            for red in C:
                pair = (x&red,y&~red)
                new=data[pair]
                obs.update(new)
                assert not new[0]
                e2+=energies[pair];trials+=1
            q=sum(k*k for d,k in full.items()if d)
            assert all(4*obs[d]==len(C)*k for d,k in full.items()if d)
            assert 16*e2>=q*len(C)
    print('Independent colour check:',count,'ordered set pairs,',overlap,'with overlap,',trials,'colourings.')


def checks():
    check_files()
    cone()
    colors()
    runpy.run_path(str(ROOT / "one_view.py"))["run"]()


if __name__ == "__main__":
    report = StringIO()
    with redirect_stdout(report):
        checks()
    actual = report.getvalue()
    print(actual, end="")
    if actual != (ROOT / "checks.txt").read_text(encoding="utf-8"):
        raise SystemExit("The output differs from checks.txt.")
    print("PASS: output matches checks.txt. These are finite checks only.")
