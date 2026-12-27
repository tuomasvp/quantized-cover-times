"""Independent exact tests for the resistance and permutation argument."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random
from checks import simple, inv, matrix, dot, check_chain

def reversible_cases():
    for n in range(2,6):
        yield from simple(n,False)
    r=Random(344227)
    for n in range(3,8):
        for j in range(10):
            a=[[0]*n for _ in range(n)]
            for i in range(n):
                a[i][i]=r.choice([0,1,100,10**6])
                for k in range(i):
                    a[i][k]=a[k][i]=r.randrange(1,80)
            yield a

def test(W):
    n=len(W)
    V=tuple(range(n))
    d=list(map(sum,W))
    pi=[F(y,sum(d)) for y in d]
    P=[[F(x,d[i]) for x in row] for i,row in enumerate(W)]
    I=[[F(i==j) for j in V] for i in V]
    L=[[I[i][j]-P[i][j] for j in V] for i in V]
    hit=[]
    meanmin=[F(0)]
    for size in range(1,n+1):
        tot=0
        for T in combinations(V,size):
            S=tuple(i for i in V if i not in T)
            h=[F(0)]*n
            if S:
                z=inv([[L[i][j] for j in S] for i in S])
                for i,row in zip(S,z): h[i]=sum(row)
            tot+=dot(pi,h)
            if size==1: hit.append(h)
        meanmin.append(tot/comb(n,size))
    H=list(zip(*hit))
    b=[dot(pi,h) for h in hit]
    # The first j entries form a uniform j-set. Inclusion-exclusion
    # averages the maximum by using mean hitting times of uniform r-sets.
    B=[sum((-1)**(t+1)*comb(j,t)*meanmin[t] for t in range(1,j+1)) for j in range(n+1)]
    assert B[1]==sum(b)/n
    assert B[-1]>=2*dot(pi,b)
    for i,j in combinations(V,2):
        assert H[i][j]-H[j][i]==b[j]-b[i]
    count=steps=0
    Q=matrix(n)
    T=I
    for m in range(1,9):
        Q=[[x+y for x,y in zip(row,t)] for row,t in zip(Q,T)]
        T=[[dot(row,col) for col in zip(*P)] for row in T]
        if m not in (2,4,8): continue
        a=[Q[i][i] for i in V]
        for i,j in combinations(V,2):
            R=H[i][j]+H[j][i]
            rhs=a[i]/pi[i]+a[j]/pi[j]-2*Q[i][j]/pi[j]
            assert R>=rhs
            count+=1
        for j in range(2,n+1):
            # The increment estimate actually holds for all j through n.
            rhs=(min(a)/max(pi)-(max(b)-min(b))/2)/j-F(m,n-j+1)/min(pi)
            assert B[j]-B[j-1]>=rhs
            steps+=1
    return count,steps

def main():
    if not __debug__: raise RuntimeError("Enable assertions")
    cases=pairs=steps=0
    for W in reversible_cases():
        c,s=test(W)
        pairs+=c
        steps+=s
        cases+=1
    print("Reversible cases",cases)
    print("Truncated resistance inequalities",pairs)
    print("Permutation increment inequalities",steps)
    positive=total=0
    for n in (32,128,1024,8192,65536,2**24):
        for p in (F(1),F(1,2),F(1,10),F(1,100)):
            for m in (2,4,8,16,32,64,128):
                # P=(1-p)I+pU. After the first target each new discovery
                # is a coupon in the i.i.d. uniform refresh process.
                a=F(m,n)+(1-F(1,n))*(1-(1-p)**m)/p
                for j in (2,3,4,8,16,n//4,n//2,n):
                    exact=F(n,j)/p
                    bound=n*a/j-F(m*n,n-j+1)
                    assert exact>=bound
                    total+=1
                    positive+=int(bound>0)
    print("Uniform refresh bounds and strictly positive bounds",total,positive)
    scans=0
    for q,m in [(2,2),(2,3),(3,2),(4,2)]:
        n=q*m
        for t in (2,10,10**6):
            W=[[0]*n for _ in range(n)]
            for i in range(n):
                if i%m==m-1:
                    W[i][i-m+1]=t-1
                    W[i][(i+1)%n]=1
                else:
                    W[i][i+1]=1
            C,K,_,_=check_chain(W)
            assert K==F(m-1+(q-1)*m*t,2)
            assert 2*K<=C<=2*K+m
            scans+=1
    print("Directed scan models",scans)
    print("All return and scan checks passed.")

if __name__=="__main__": main()

