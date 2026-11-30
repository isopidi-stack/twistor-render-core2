"""Exact Gaussian rational arithmetic via pairs; exploratory identities only."""
from fractions import Fraction as F
from itertools import product

def c(a=0,b=0): return F(a),F(b)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def neg(a): return -a[0],-a[1]
def mul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def conj(a): return a[0],-a[1]
def norm(a): return sum(x*x for x in a)
def div(a,b): return tuple(x/norm(b) for x in mul(a,conj(b)))
def matvec(M,p): return tuple(add(mul(row[0],p[0]),mul(row[1],p[1])) for row in M)
def incidence(X,p): return tuple(mul(c(0,1),v) for v in matvec(X,p))
count=0
for a,b,x,y,z,s in product(range(-1,2),repeat=6):
    p=(c(a,b),c(1,-1))
    X=((c(z),c(x,-y)),(c(x,y),c(-z)))
    # Hermitian rank-one displacement vv† with v†p=0.
    v=(neg(conj(p[1])),conj(p[0]))
    Y=tuple(tuple(add(X[i][j],mul(c(s),mul(v[i],conj(v[j])))) for j in range(2)) for i in range(2))
    assert incidence(X,p)==incidence(Y,p);count+=1
    lam=c(2,-3)
    assert incidence(X,tuple(mul(lam,t) for t in p))==tuple(mul(lam,t) for t in incidence(X,p));count+=1
    w=c(a,1);q=div(add(w,c(s)),w);f=c(x,y);g=c(z,1)
    assert mul(conj(div(g,conj(q))),mul(q,f))==mul(conj(g),f);count+=1
print(f'{count} exact assertions passed')
