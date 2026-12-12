"""Rigorous enclosures for 199 transmission ages, no global calendar cap.
Run as python cactus.py tmp_rds rep-combined_empirical_diff_fs.csv.
The data stay in memory. Outputs include only aggregate results.
"""
import collections, csv, math, mmap, struct, sys
from decimal import Decimal as R, getcontext
from fractions import Fraction as F
getcontext().prec=86
def block_routes(path):
    # Read only the four integer slices for network 89.
    with open(path,'rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as m:
        n=6634423
        def value(col,i):return struct.unpack_from('>i',m,716660015+col*(8+4*n)+8+4*i)[0]
        def lower(x):
            l,r=0,n
            while l<r:
                h=(l+r)//2
                if value(2,h)<x:l=h+1
                else:r=h
            return l
        g=collections.defaultdict(set)
        for i in range(lower(89),lower(90)):
            a,b=value(0,i),value(1,i)
            if a!=b:g[a].add(b);g[b].add(a)
    def flood(x):
        q=[x];seen={x}
        for v in q:
            for w in g[v]-seen:q.append(w);seen.add(w)
        return seen
    V=max(map(flood,g),key=len)
    assert len(V)==60
    edges={(x,y) for x in V for y in g[x] if x<y}
    assert len(edges)==61
    # A removed bridge disconnects its endpoints. A removed cycle edge
    # leaves a single alternate path, which determines the cyclic order.
    blocks=[]
    while edges:
        x,y=edges.pop();q=[x];prev={x:None}
        for v in q:
            for w in g[v]:
                if w not in prev and (v,w)!=(x,y):q.append(w);prev[w]=v
        if y not in prev:blocks.append((x,y));continue
        cycle=[y]
        while cycle[-1]!=x:
            v=cycle[-1];w=prev[v]
            edges.remove((min(v,w),max(v,w)))
            cycle.append(w)
        blocks.append(tuple(cycle))
    # Incidence graph on original vertices + blocks is a tree.
    assert sum(map(len,blocks))==len(V)+len(blocks)-1
    through={x:[b for b in blocks if x in b] for x in V}
    routes=collections.Counter()
    for s in V:
        seen=set()
        def walk(x,previous,factors):
            assert x not in seen
            seen.add(x)
            routes[tuple(sorted(factors))]+=1
            for block in through[x]:
                if block==previous:continue
                for y in block:
                    if x==y:continue
                    d=abs(block.index(y)-block.index(x))
                    factor=(1,0) if len(block)==2 else tuple(sorted((d,len(block)-d)))
                    walk(y,block,factors+[factor])
        walk(s,None,[])
        assert seen==V
    assert sum(routes.values())==3600
    print('Network 89. Cycle lengths',sorted(len(b) for b in blocks if len(b)>2),'block route types',len(routes))
    return routes

# Decimal exp() is correctly rounded. Its immediate predecessor and successor
# bracket the true value. All subsequent operations use integer or rational arithmetic.
S=10**58
def amplitude(t):
    u=R(4-t).exp()
    def floor(x):
        z=F(x)*F(2*t-1,7)**3
        return math.isqrt(z.numerator*S*S//z.denominator)
    return floor(u.next_minus()),floor(u.next_plus())+1
shape=[amplitude(i) for i in range(1,200)]
def moments(D):
    u=F(D-1,D); h=F(2*D-1,2*D)
    def hit(c):return h*c*(1-(u*(1-c))**199)/(1-u*(1-c))
    c=F(3,10);T=hit(c);M=2*T-hit(c*(2-c))
    # Distribution of the number of transmission opportunities truncated at 199.
    w=[(2*D-1)*(D-1)**(k-1)*D**(198-k) for k in range(1,199)]
    w.append((2*D-1)*(D-1)**198)
    Z=2*D**199
    assert F(sum(w),Z)==h
    def evaluate(a,power=1):
        low=high=S;X=Y=0
        for weight,(l,r) in zip(w,shape):
            low=low*(S*S-a*r)//(S*S)
            high=-(-high*(S*S-a*l)//(S*S))
            assert 0<=low<=high<=S
            X+=weight*(S-high)**power;Y+=weight*(S-low)**power
        return F(X,Z*S**power),F(Y,Z*S**power)
    l=0;r=S-100
    assert evaluate(l)[1]<T<evaluate(r)[0]
    for _ in range(145):
        mid=(l+r)//2
        x,y=evaluate(mid)
        if y<T:l=mid
        elif x>T:r=mid
        else:raise AssertionError('Insufficient resolution')
    a,b=evaluate(l,2)[0],evaluate(r,2)[1]
    assert 0<a<=b<T and b-a<F(1,10**41)
    return T,M,a,b,l,r

def components(routes):
    # For exact T and m2 the transfer through a cycle has the common-source
    # correction m2*T**(j+k-2). Distinct factors use disjoint outgoing tails.
    def average(T,m2):
        K=10**46
        low=high=0
        factors={}
        for route,count in routes.items():
            x=y=1
            for j,k in route:
                if (j,k) not in factors:
                    z=T if k==0 else T**j+T**k-m2*T**(j+k-2)
                    assert 0<z<1
                    factors[j,k]=(int(K*z),-((-K*z)//1))
                a,b=factors[j,k];x*=a;y*=b
            low+=count*(K*x//K**len(route))
            high+=count*(-(-K*y//K**len(route)))
        return F(low,60*K),F(high,60*K)
    return average
def deadline(routes,D,l,r):
    # Union bound over ordered simple paths. A calendar-late case has a
    # successful path of delay over 200. Distinct tails on a simple path
    # yield independent defective delay generating functions.
    z=F(4,3);h=F(2*D-1,2*D);u=F(D-1,D);c=F(3,10)
    mc=h*c*z/(1-u*z*(1-c))
    # For front loads, directly enclose the generating function by upper
    # age-specific success and upper preceding no-success factors.
    ceil=lambda x:-(-x//1)
    mf=F(0);prefix=S
    for i,(a,b) in enumerate(shape):
        mf+=h*z*(z*u)**i*F(prefix*r*b,S**3)
        prefix=ceil(F(prefix*(S*S-l*a),S*S))
    def loss(m):
        num=0
        for route,count in routes.items():
            if route:num+=count*math.prod(m**j+(m**k if k else 0) for j,k in route)
        return num/(60*z**201)
    return loss(mc),loss(mf)
def show(z):
    return f'{float(z):.14g}'
def main():
    routes=block_routes(sys.argv[1]);avg=components(routes);losses=[]
    with open(sys.argv[2]) as f:
        rows={int(r['D']):r for r in csv.DictReader(f) if int(r['net_num'])==89 and F(r['c'])==F(3,10)}
    print('D  constant_mean   front_mean    front_minus_constant_interval  observed  SE  (observed-true)/SE')
    for D in range(9,15):
        T,M,A,B,l,r=moments(D);losses.append((D,*deadline(routes,D,l,r)))
        c,d=avg(T,M);e,f=avg(T,B)[0],avg(T,A)[1]
        lower=e-d;upper=f-c
        assert lower<upper<0 and upper-lower<F(1,10**36)
        row=rows[D]
        obs=F(row['fs_diff_mean']);se=F(row['fs_diff_sd'])/100
        x=lower*10**16//1;y=-(-upper*10**16//1)
        print(D,show(c),show(e),f'[{R(x)/10**16:.16f}, {R(y)/10**16:.16f}]',show(obs),show(se),show((obs-lower)/se))
    print('Upper bounds on expected calendar loss in people (constant, front)')
    for D,x,y in losses:
        print(D,*[R(-(-v*10**28//1))/10**28 for v in [x,y]])
if __name__=='__main__':main()
