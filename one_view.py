"""Exact regression checks for the single-observer reduction. No general proof.
Python 3.10+ standard library. Run with -I -S -B. Each row operation uses integers.
"""
from pathlib import Path
from hashlib import sha256
from itertools import product, combinations
from functools import reduce
from math import gcd, comb
from operator import mul

R=Path(__file__).resolve().parent
def demand(ok,*info):
    if not ok: raise ArithmeticError(info)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(t,a):return tuple(t*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    x,y,z=a
    r,s,t=b
    return (y*t-z*s,z*r-x*t,x*s-y*r)
def view(z,uv):
    u,v=uv
    return sub(v,cross(z,u))
def graph(z,pq):
    p,q=pq
    a,b,c=z
    x,y,t=add(p,q)
    return sub(sub(p,q),(b*t-c*y,c*x-a*t,a*y-b*x))
def endpoints(uv):
    u,v=uv
    return add(u,v),sub(u,v)
zero=(0,0,0)
E=((1,0,0),(0,1,0),(0,0,1))
def mono(n,d):
    if n==0:
        yield ()
        return
    for i in range(d+1):
        for r in mono(n-1,d-i):
            yield (i,*r)
def monval(x,c):return reduce(mul,(xi**ci for xi,ci in zip(x,c)),1)
def rank(rows):
    # Each elimination step discards a positive common factor, preserving Q-rank.
    piv={}
    for row in rows:
        a={j:s for j,s in row.items()if s}
        while a:
            j=min(a)
            if j not in piv:
                g=gcd(*a.values())
                piv[j]={i:v//g for i,v in a.items()}
                break
            b=piv[j];m=b[j];n=a[j]
            d=gcd(m,n);m//=d;n//=d
            tmp={i:v*m for i,v in a.items()}
            for i,v in b.items():tmp[i]=tmp.get(i,0)-n*v
            g=gcd(*tmp.values())
            a={i:v//g for i,v in tmp.items() if v}
    return len(piv)
def point_rank(points,n,d):
    cols=list(mono(n,d))
    return rank({j:monval(x,c)for j,c in enumerate(cols)}for x in points)
def section_rank(S,z,d):return point_rank([view(z,x)for x in S],3,d)
def grid_rank(S,d):
    # A translated, non-rectangular grid on each flat, independent of coefficient extraction.
    grid=[(2*i+1,3*j-4,5*k+2)for i,j,k in mono(3,d)]
    return point_rank([z+graph(z,endpoints(s))for s in S for z in grid],6,d)
def mul_form(P,L):
    ans={}
    for a,c in P.items():
        for b,v in L.items():
            w=add(a,b)
            ans[w]=ans.get(w,0)+c*v
    return {k:v for k,v in ans.items()if v}
def ambient_rank(S,d):
    # Coefficients in z of each monomial on each graph, using x rather than 2x.
    cols=list(mono(6,d))
    def rows():
        for u,v in S:
            linear=[{e:1}for e in E]
            for j in range(3):
                L={e:-cross(e,u)[j]for e in E}
                L[zero]=v[j]
                linear.append({a:c for a,c in L.items()if c})
            out={}
            for c,alpha in enumerate(cols):
                P={zero:1}
                for idx,pow0 in enumerate(alpha):
                    for _ in range(pow0):
                        P=mul_form(P,linear[idx])
                for e,b in P.items():out.setdefault(e,{})[c]=b
            yield from out.values()
    return rank(rows())
def cap(S):
    # Only for small samples. No optimisation package.
    m=len(S)
    reach=[sum(1<<j for j,(a,b) in enumerate(S) if j>i and not dot(sub(u,a),sub(v,b)))
              for i,(u,v)in enumerate(S)]
    out=0
    def search(base,todo):
        nonlocal out
        out=max(out,base)
        while base+todo.bit_count()>out:
            t=todo&-todo
            todo-=t
            search(base+1,todo&reach[t.bit_length()-1])
    search(0,(1<<m)-1)
    return out
def run():
    code='173049b60141056c6121bdf049ed73832ce5a1619cb782475127ea70e3d01edb'
    src=R/'One-view.tex'
    demand(sha256(src.read_bytes()).hexdigest()==code,src)
    Z=[zero,*E,(1,1,1),(3,-5,7),(-1,4,0),(2,7,-4),(-4,-7,3)]
    def normalise(S):
        for s in S:
            for z in Z:
                demand(graph(z,endpoints(s))==scale(2,view(z,s)),z,s)
        for a,b in combinations(S,2):
            u,v=a;x,y=b;p,q=endpoints(a);r,t=endpoints(b)
            demand(dot(sub(p,r),sub(p,r))-dot(sub(q,t),sub(q,t))==4*dot(sub(u,x),sub(v,y)))
    cases=0
    for d in (1,2,3):
        F=list(mono(3,d));L=list(mono(2,d));H=list(mono(2,2*d))
        S0=[(x,zero)for x in F]
        S1=[((i,0,0),(i,0,0))for i in range(2*d+1)]
        S2=[(zero,(i,i*i,0))for i in range(2*d+1)]
        S3=[(zero,(a,b,a*a+b*b))for a,b in H]
        S4=[((0,0,a*a+b*b),(a,b,0))for a,b in H]
        S5=[((i,2*i,i),(i,0,0))for i in range(d+1)]
        S6=[((x,y,z),(x-y,z+x,y-z))for x,y,z in F]
        S7=[((0,0,i*i),(i,0,0))for i in range(2*d+1)]
        for label,S,expect in [('free',S0,len(L)),('line',S1,d+1),('conic',S2,2*d+1),
                ('paraboloid',S3,(d+1)**2),('two',S4,len(L)),
                ('graph',S5,d+1),('full',S6,len(F)),('moving',S7,2*d+1)]:
            normalise(S)
            tests=[section_rank(S,z,d)for z in Z]
            demand(max(tests)==expect,(label,d,tests,expect))
            if label=='moving':demand(min(tests)<expect)
            if label=='free':demand(tests[0]==1 and cap(S)==len(S))
            if label=='two':demand(cap(S)==len(S))
            if label=='line':demand(cap(S)==1)
            g=ambient_rank(S,d)
            i=grid_rank(S,d)
            demand(g==i and g<=len(F)*expect,label,g,i)
            if d==1 or (d==2 and label in ('moving','graph','line','free')):
                g2=ambient_rank(S,2*d)
                demand(len(F)*expect<=g2<=64*g,label,g,g2)
            print(label,d,len(S),cap(S),min(tests),expect,g,flush=True)
            cases+=1
    # Degree-D interpolation on a grid simplex. Changing the cap is essential.
    for d in range(1,151):
        a,b=comb(d+3,3),comb(d+2,2)
        demand(3*a==(d+3)*b)
        if d>=6:demand(a*b>0 and a>=d**3//6)
    print('PASS',cases,'examples. Columns: family, degree, sample, isotropic maximum,',
          'smallest tested rank, attained bound, ambient rank. Finite checks only.')
if __name__=='__main__':run()

