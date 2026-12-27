"""Rational checks for the cycle-limit manuscript. Python 3.10+ without -O."""
from itertools import product
from math import gcd, factorial
from fractions import Fraction as F
from itertools import permutations, combinations
from functools import lru_cache
import random, csv

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def mv(M,v):
    return [dot(row,v) for row in M]

def inv(A):
    n=len(A)
    B=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        k=next(k for k in range(j,n) if B[k][j])
        B[j],B[k]=B[k],B[j]
        b=B[j][j]
        B[j]=[x/b for x in B[j]]
        for k in range(n):
            if k!=j and (b:=B[k][j]):
                B[k]=[x-b*y for x,y in zip(B[k],B[j])]
    return [row[n:] for row in B]

def matrix(n):
    return [[F(0)]*n for _ in range(n)]

def conn(W):
    n=len(W)
    for M in (W,list(zip(*W))):
        S={0}
        for _ in range(n):
            T=S|{j for i in S for j in range(n) if M[i][j]}
            if S==T: break
            S=T
        if len(S)!=n: return False
    return True

def simple(n,directed):
    pairs=[(i,j) for i in range(n) for j in range(n)
           if (i!=j if directed else i<j)]
    for mask in range(1<<len(pairs)):
        W=[[0]*n for _ in range(n)]
        for k,(i,j) in enumerate(pairs):
            W[i][j]=(mask>>k)&1
            if not directed: W[j][i]=W[i][j]
        if conn(W): yield W

def cycle(P):
    return (len({P[i][i] for i in range(len(P))})==1 and
            all(sum(x>0 for j,x in enumerate(row) if i!=j)==1
                for i,row in enumerate(P)))


def enumeration():
    """Necessary order and race constraints on a finite atomic limit."""
    counts=[]
    for n,M in [(2,5),(3,5),(4,5),(5,3)]:
        V=tuple(range(n))
        perms=tuple(permutations(V))
        triples=list(combinations(V,3))
        weights=[s for s in product(range(1,5),repeat=n) if gcd(*s)==1]
        pairs=list(combinations(V,2))
        basic=regular=passed=0
        for seq in product(range(1,M+1),repeat=len(pairs)):
            if gcd(*seq)!=1: continue
            R=[[0]*n for _ in V]
            for (i,j),r in zip(pairs,seq): R[i][j]=R[j][i]=r
            if any(not (max(R[i][j],R[j][k])<=R[i][k]<=R[i][j]+R[j][k])
                   for i,j,k in triples): continue
            basic+=1
            # Potential differences cancel in the triangle slacks.
            H=[[R[i][j] if i>j else 0 for j in V] for i in V]
            allowed=[]
            for o in perms:
                if all(H[i][j]+H[j][k]==H[i][k] for i,j,k in combinations(o,3)):
                    allowed.append(o)
            for s in weights:
                rows=mv(R,s)
                v=min(rows)
                if rows[0]!=v or rows[-1]!=v: continue
                regular+=1
                # Every contact label starts an auxiliary saturated order.
                # A nonzero race probability needs an order realizing it.
                good=True
                for a in V:
                    if rows[a]!=v: continue
                    cand=[o for o in allowed if o[0]==a and rows[o[-1]]==v]
                    if not cand:
                        good=False
                        break
                    for i,j in pairs:
                        r=H[a][i]+H[i][j]-H[a][j]
                        assert 0<=r<=R[i][j]
                        if r and not any(o.index(j)<o.index(i) for o in cand):
                            good=False
                        if r<R[i][j] and not any(o.index(i)<o.index(j) for o in cand):
                            good=False
                        if not good: break
                    if not good: break
                if good:
                    passed+=1
                    assert len(set(s))==1 and len(set(seq))==1
        counts.append((n,M,basic,basic*len(weights),regular,passed))
        assert passed==1
    print("Atomic tests: classes, grid max, metrics, metric/weight pairs, boundary minima, survivors")
    for row in counts: print(*row)
    print("Metric/weight pairs",sum(x[3] for x in counts))

def slacks():
    # Test each coordinate of the three potentials and three distances.
    for k in range(6):
        x,y,z,a,b,c=[int(i==k) for i in range(6)]
        h=(x,y,z)
        A=[[0,0,0],[a,0,0],[c,b,0]]
        H=[[A[i][j]+h[i]-h[j] for j in range(3)] for i in range(3)]
        assert [H[i][j]+H[j][l]-H[i][l] for i,j,l in permutations(range(3))]==[
            0,b,a,c-a,c-b,a+b-c]
    print("Six triple slacks verified as linear forms.")

def check_chain(W):
    n=len(W)
    V=tuple(range(n))
    P=[[F(x,sum(row)) for x in row] for row in W]
    B=[[F(i==j)-P[i][j] for j in V] for i in V]
    pi=mv(inv([[1+B[j][i] for j in V] for i in V]),[1]*n)
    assert min(pi)>0 and sum(pi)==1 and mv(list(zip(*P)),pi)==pi
    @lru_cache(None)
    def Z(S):
        sub=inv([[B[i][j] for j in S] for i in S])
        Z0=matrix(n)
        for i,row in zip(S,sub):
            for j,x in zip(S,row): Z0[i][j]=x
        return Z0
    def outside(S):
        return tuple(i for i in V if i not in S)
    H=list(zip(*(list(map(sum,Z(outside((j,))))) for j in V)))
    K=dot(H[0],pi)
    assert all(x==K for x in mv(H,pi))
    g=mv(list(zip(*H)),pi)
    R=[[H[i][j]+H[j][i] for j in V] for i in V]
    for j in V:
        zz=Z(outside((j,)))
        for i in V:
            for y in V:
                assert zz[i][y]==pi[y]*(H[i][j]+H[j][y]-H[i][y])
        rev=inv([[B[y][i]*pi[y]/pi[i] for y in outside((j,))] for i in outside((j,))])
        assert list(map(sum,rev))==[H[j][i]+g[j]-g[i] for i in outside((j,))]
    for x,y in combinations(V,2):
        hit=mv(Z(outside((x,y))),[row[y] for row in P])
        for i in V:
            assert R[x][y]*(int(i==y)+hit[i])==H[i][x]+H[x][y]-H[i][y]
    G=matrix(n)
    M2=[F(0)]*n
    for m in range(1,n):
        sign=(-1)**(n-m+1)
        for S in combinations(V,m):
            z=Z(S)
            mu=list(map(sum,z))
            for i in S:
                M2[i]+=2*sign*dot(z[i],mu)
                for j in S: G[i][j]+=sign*z[i][j]
    M1=list(map(sum,G))
    # Independently solve the two cover-moment equations on the set of
    # already visited states until the next new discovery.
    @lru_cache(None)
    def moments(S):
        if S==V: return [F(0)]*n,[F(0)]*n
        a,b=[F(1)]*n,[F(0)]*n
        for j in outside(S):
            y,t=moments(tuple(sorted(S+(j,))))
            for i in S:
                a[i]+=P[i][j]*y[j]
                b[i]+=P[i][j]*t[j]
        m=mv(Z(S),a)
        return m,mv(Z(S),[2*x+y for x,y in zip(m,b)])
    for i in V:
        t,s=moments((i,))
        assert (t[i],s[i])==(M1[i],M2[i])
    C=dot(pi,M1)
    Vc=(dot(pi,M2)-C*C)/(4*K*K)
    Vr=sum(pi[i]*pi[j]*R[i][j]**2 for i in V for j in V)/(4*K*K)-1
    assert C>=2*K and (C==2*K)==cycle(P)
    if C==2*K: assert Vc==Vr==F(1,n-1)
    # Check the residual inequality before rescaling by K.
    u=[(M1[i]+sum(pi[j]*G[j][i] for j in V)/pi[i])/2-K-g[i] for i in V]
    assert dot(pi,u)==C-2*K
    assert sum(pi[i]*min(u[i],0) for i in V)**2<=(C-2*K)*C
    return C,K,Vc,Vr

def models():
    count=0
    for q in range(2,17):
        for p in (F(1),F(1,2),F(1,17),F(1,10000)):
            T=[[F(i==j)-p*int(j==(i+1)%q)-(1-p)*int(i==j)
                 for j in range(q-1)] for i in range(q-1)]
            N=inv(T)
            V=[F(1)]*(q-1)
            for ell in range(1,7):
                V=[ell*x for x in mv(N,V)]
                for i,x in enumerate(V):
                    d=q-1-i
                    assert x==F(factorial(d+ell-1),factorial(d-1))/p**ell
                    count+=1
    print("Cycle hitting moments checked",count)

def main():
    if not __debug__: raise RuntimeError("Run without -O")
    slacks()
    enumeration()
    models()
    rng=random.Random(261226)
    def cases():
        for n in range(2,5):
            for W in simple(n,True): yield "digraph",W
        for n in range(2,7):
            for s in (1,10,10**4,10**10):
                yield "held-cycle",[[int(j==(i+1)%n)+s*int(i==j)
                                     for j in range(n)] for i in range(n)]
                for k in range(6):
                    W=[[rng.randrange(8) for j in range(n)] for i in range(n)]
                    for i in range(n):
                        W[i][(i+1)%n]+=1
                        W[i][i]+=rng.choice([0,1,s])
                    yield "weighted",W
        for s in (1,2,100,10**5,10**10):
            yield "midpoint",[[s-1,1,0],[1,0,1],[0,1,s-1]]
        for q,m in [(2,2),(2,3),(3,2),(4,2)]:
            for s in (2,100,10**7):
                yield "phases", [[(s-1)*int(i//m==j//m)+int((i//m+1)%q==j//m)
                                   for j in range(q*m)] for i in range(q*m)]
    counts={}
    with open("cases.csv","w",encoding="utf-8",newline="") as out:
        writer=csv.writer(out,lineterminator="\n")
        writer.writerow(["type","states","row_weights","C","K","Gamma","Var_Poissonized_cover_over_2K",
                         "Var_mean_commute_over_2K"])
        for tag,W in cases():
            C,K,Vc,Vr=check_chain(W)
            if tag=="midpoint":
                s=W[0][0]+1
                assert K==s+F(s,s+1)
            if tag=="phases":
                m=sum(int(x>0) for x in W[0])//2
                q=len(W)//m
                s=sum(W[0])//m
                assert K==q*(m-1)+F((q-1)*s,2)
            line=counts.setdefault(tag,[0,0])
            line[0]+=1
            line[1]+=int(C==2*K)
            writer.writerow([tag,len(W)," / ".join(" ".join(map(str,row)) for row in W),C,K,C/K,Vc,Vr])
    print("Chains and equality cases")
    for k,v in counts.items(): print(k,*v)
    print("Total",*[sum(x) for x in zip(*counts.values())])
    assert counts["digraph"]==[1625,9]
    print("All exact checks passed.")
if __name__=="__main__": main()

