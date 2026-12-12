"""Integer interval arithmetic for the Burchard et al. (2026) profile grid.
See profile-sources.md for the horizon, coin ordering and source version.
All inversions, moment enclosures, signed count and censoring bounds use
integers or fractions. No Monte Carlo or binary floating point is used.
"""
import csv
from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod
from pathlib import Path
from functools import lru_cache
from itertools import combinations
from collections import Counter

ROOT=Path(__file__).resolve().parent
S=10**54
def ceilq(x):return -(-x.numerator//x.denominator)
def fl(x):return x.numerator//x.denominator
def show(x,upper=False,d=12):
    z=(ceilq if upper else fl)(x*10**d)
    return ('-' if z<0 else '')+str(abs(z)//10**d)+'.'+str(abs(z)%10**d).zfill(d)

def get_shape():
    # exp(1/2), enclose omitted series by twice its first term.
    L=sum(Q(1,2**j*factorial(j)) for j in range(56))
    U=L+Q(2,2**56*factorial(56))
    # e^((4-t)/2) multiplies sqrt(((2t-1)/7)^3).
    out=[]
    for t in range(1,201):
        if t==4:out.append((S,S));continue
        R=isqrt((2*t-1)**3*S*S//343)
        a,b=sorted([L**(4-t),U**(4-t)])
        lo,hi=fl(R*a),ceilq((R+1)*b)
        assert 0<=lo<=hi<S
        out.append((lo,hi))
    return out
SHAPE=get_shape()
def vector(alpha,N,which):
    if which:return [ -(-alpha*q//S) for p,q in SHAPE[:N]]
    return [alpha*p//S for p,q in SHAPE[:N]]

def H(v,D,d,up):
    # Future chance of >=1 success on d edges, starting at age t,
    # scaled by S, on endpoints v (daily probabilities also scaled by S).
    # (1-1/2D)(1-f)+(1-1/D) f H_next, f=(1-v/S)^d.
    # Increasing in v and H_next for H_next in [0,1].
    x=0; power=S**d; den=2*D*power
    for p in reversed(v):
        f=(S-p)**d
        num=(2*D-1)*(power-f)*S+2*(D-1)*f*x
        x=(num+(den-1 if up else 0))//den
    return x
def matched(c,D,N):
    assert (c*S).denominator==1
    const=[int(c*S)]*N
    TL,TU=[H(const,D,1,u) for u in [0,1]]
    lo,hi=S//10**8,999*S//1000
    assert H(vector(lo,N,1),D,1,1)<TL and H(vector(hi,N,0),D,1,0)>TU
    for _ in range(86):
        mid=(lo+hi)//2
        if H(vector(mid,N,1),D,1,1)<TL:lo=mid
        elif H(vector(mid,N,0),D,1,0)>TU:hi=mid
        else:raise ArithmeticError('increase precision')
    assert (hi-lo)*10**24<S
    return (lo,hi),(const,const),(vector(lo,N,0),vector(hi,N,1))
def failure(v,D):
    pairs=[(S,S)]
    for d in range(1,8):
        a,b=S-H(v[1],D,d,1),S-H(v[0],D,d,0)
        assert 0<=a<=b<=S and (b-a)*10**22<S
        pairs.append((a,b))
    return pairs
@lru_cache(None)
def structure(n,bits):
    neigh=[0]*n
    for x,(i,j) in zip(bits,combinations(range(n),2)):
        if x=='1':neigh[i]|=1<<j;neigh[j]|=1<<i
    forW=[]
    for W in range(1,1<<n):
        degrees=[(A&~W).bit_count() for A in neigh]
        def factors(B):return tuple(degrees[i] for i in range(n) if B>>i&1)
        prev=[]
        T=(W-1)&W
        while T:
            prev.append((T,factors(W^T)))
            T=(T-1)&W
        forW.append((W,W.bit_count(),factors(W),prev))
    return forW
def mean(n,bits,m):
    # Sum the closed-cut equations over all n possible seeds.
    # The scale of a reached-set mass is S^|W|.
    lower=[0]*(1<<n);upper=lower.copy()
    L=U=masslo=masshi=0
    for W,d,indices,prev in structure(n,bits):
        x=d*prod(m[i][0] for i in indices)
        y=d*prod(m[i][1] for i in indices)
        for T,inds in prev:
            x-=upper[T]*prod(m[i][1] for i in inds)
            y-=lower[T]*prod(m[i][0] for i in inds)
        x=max(0,x)
        assert x<=y
        lower[W],upper[W]=x,y
        a,b=x*S**(n-d),y*S**(n-d)
        L+=d*a; U+=d*b; masslo+=a;masshi+=b
    den=n*S**n
    assert masslo<=den<=masshi and (U-L)*10**14<den
    return Q(L,den),Q(U,den)
def cap(n,D):
    # A shortest time-respecting path is simple. Conditional on success,
    # a constant-profile delay is geometric with parameter h, truncated
    # to N. Use h at c=.10. For the peaked profile use upper moments of
    # delay on success times the probability of success, at z=3/2.
    h=1-Q(D-1,D)*Q(9,10)
    z=Q(3,2)
    q=Q(61,100)*z*Q(D-1,D)
    # f_t <= 2 t^2 (.61)^t from exp(2)/3.5^1.5 <2 and exp(-1/2)<.61.
    assert all(Q(b,S)<=2*t*t*Q(61,100)**t for t,(_,b) in enumerate(SHAPE,1))
    M=2*z*(1+q)/(1-q)**3
    front=const=Q(0)
    for k in range(1,n):
        num=factorial(n-1)//factorial(n-1-k)
        const+=num*sum(comb(200,j)*h**j*(1-h)**(200-j) for j in range(k))
        front+=num*M**k/z**201
    return const,front
cap=lru_cache(None)(cap)
def delta(n,bits,A,B,D):
    a,b=mean(n,bits,A);c,d=mean(n,bits,B)
    e,f=cap(n,D)
    # Only the front loss lowers the difference, only the constant loss raises it.
    return c-b-f,d-a+e
def main():
    graphs=list(csv.DictReader((ROOT/'graphs.csv').open()))
    for N in [199,200]:
        for c,sgn in [(Q(1239388,10**7),1),(Q(1239389,10**7),-1)]:
            alpha,C,F=matched(c,7,N)
            L,U=delta(3,'111',failure(C,7),failure(F,7),7)
            assert (L>0 if sgn==1 else U<0)
            print('N',N,'D 7 triangle at c',show(c,d=7),'difference in',show(L),show(U,True))
    print('Max calendar loss bounds for n<=7, D=7..14, c>=0.1 (constant, front)',*[show(x,True,15) for x in cap(7,14)])
    rows=0;counts=Counter()
    from sensitivity import orders
    regimes=Counter(); signs=Counter()
    details=(ROOT/'grid_test.csv').open('w',newline='')
    cw=csv.writer(details)
    cw.writerow(['D','c','first_day_upper','H2_gap_low','H2_gap_high','K3_low','K3_high','K8_low','K8_high'])
    with (ROOT/'profile_grid.csv').open('w',newline='') as f:
        wr=csv.writer(f)
        wr.writerow(['D','c','alpha_low','alpha_high','n','upper','count','gap_low','gap_high','escape_gap_low','escape_gap_high','sign','escape_sign'])
        for D in range(7,15):
            for tenth in range(2,7):
                c=Q(tenth,20)
                (lo,hi),C,F=matched(c,D,199)
                A,B=failure(C,D),failure(F,D)
                assert F[1][0]<C[0][0]
                r,s=Q(A[2][0]-B[2][1],S),Q(A[2][1]-B[2][0],S)
                l,u=delta(3,'111',A,B,D);x,y=delta(8,'1'*28,A,B,D)
                assert y<0 and ((r>0 and l>0) or (s<0 and u<0))
                regimes['opposite signs' if r>0 else 'all negative without calendar cap']+=1
                cw.writerow([D,show(c,d=2),show(Q(F[1][0],S),1),show(r),show(s,1),show(l),show(u,1),show(x),show(y,1)])
                cell=Counter()
                for g in graphs:
                    n,bits,w=int(g['n']),g['upper'],int(g['count'])
                    l,u=delta(n,bits,A,B,D)
                    deg=[0]*n
                    for x,(i,j) in zip(bits,combinations(range(n),2)):
                        if x=='1':deg[i]+=1;deg[j]+=1
                    p=Q(sum(A[d][0]-B[d][1] for d in deg),S*n)
                    q=Q(sum(A[d][1]-B[d][0] for d in deg),S*n)
                    def sign(x,y):return '+' if x>0 else '-' if y<0 else '?'
                    s=sign(l,u);e=sign(p,q)
                    wr.writerow([D,show(c,d=2),show(Q(lo,S)),show(Q(hi,S),1),n,bits,w,show(l),show(u,1),show(p),show(q,1),s,e])
                    cyclic=orders(n,bits)[0]>=2
                    assert cyclic==(s!='?')
                    if cyclic:
                        assert e!='?' and min(abs(l),abs(u))>Q(2,10**5)
                        signs[s,e]+=1
                    cell[s,e]+=w;counts[s,e]+=w;rows+=1
                    if D==7 and tenth in (2,3,6) and bits=='1'*len(bits) and n in (3,4,6):
                        print('K',n,'D',D,'c',show(c,d=2),'mean gap',show(l),show(u,1),'escape',show(p),show(q,1))
                if D==7 and tenth==2:print('c=.10 D=7 household counts by sign (mean, escape)',dict(cell))
    details.close()
    print('Profile classification',dict(regimes))
    print('Cyclic topology counts, unweighted by multiplicity',dict(signs))
    assert list(regimes.values())==[14,26] and counts['+','-']==580
    print('Topologies x grid',rows,'households x grid',sum(counts.values()),'by sign (mean, escape)',dict(counts))
    assert rows==1160 and sum(counts.values())==12640
if __name__=='__main__':main()

