"""Independent structural cross-check and numerical sensitivity check.
Run from workspace root with the uncompressed pinned RDS in tmp_rds.
Use direct.cc compiled with g++ -std=c++17 -O3 -o independent-checks/corpus/direct .
No graph data exported. The direct programme passes only summary statistics.
"""
import subprocess, sys, csv, math, contextlib, io
from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
here=Path(__file__).resolve().parent
def direct_analysis():
    lines=subprocess.check_output([str(here/'direct'),'tmp_rds'],text=True).splitlines()
    direct={}
    for line in lines:
        fields,simple,raw=line.split('|')
        i,n,m,k,d,extra,para=map(int,fields.split())
        assert para==0 and i not in direct
        def read(v):
            it=map(int,v.split())
            return tuple(zip(it,it))
        direct[i]=(n,m,k,d,extra,read(simple),read(raw))
    assert len(direct)==2146
    return direct
def structural_compare(direct):
    sys.path.insert(0,str(Path("supplement").resolve()))
    import corpus
    with contextlib.redirect_stdout(io.StringIO()):
        lowlinks=corpus.study(*corpus.data('rep-compiled_pub_els.rds'))
    assert lowlinks==direct
    print('Direct test and low-link implementation agree on all 2146 IDs, component sizes, simple edges, degree maxima, D1, loop counts and both degree histograms.')
    topo=Counter(z[:5] for z in direct.values())
    rows=list(csv.reader(open('supplement/topology_counts.csv')))
    assert sorted([list(map(int,r)) for r in rows[1:]])==sorted([list(k)+[n] for k,n in topo.items()])
    print('All topology aggregates match.')
def gap_check(direct):
    # Numerical check via forward sums of the probability of first success at each age.
    # Shape from the log density of chi-square with five degrees of freedom.
    maxdeg=max(z[-1][-1][0] for z in direct.values())
    shape=[math.exp(1.5*math.log((t-.5)/3.5)-(t-4)/2) for t in range(1,200)]
    def fit(D,c):
        def H(sequence,k):
            prob,none,alive=0.,1.,1.
            terms=[]
            for p in sequence:
                hit=-math.expm1(k*math.log1p(-p))
                terms.append(alive*none*hit)
                none*=1-hit
                alive*=1-1/D
            return (1-.5/D)*math.fsum(terms)
        baseline=[c]*199
        target=H(baseline,1)
        lo,hi=0.,.9999
        for _ in range(59):
            alpha=(lo+hi)/2
            front=[alpha*v for v in shape]
            if H(front,1)>target:hi=alpha
            else:lo=alpha
        assert abs(H(front,1)-target)<1e-14
        gaps=[0.,0.]+[H(front,j)-H(baseline,j) for j in range(2,maxdeg+1)]
        first=next(j for j in range(2,maxdeg+1) if gaps[j]<0)
        assert min(gaps[2:first],default=1)>0 and max(gaps[first:])<0
        return gaps,target,first
    source=defaultdict(dict)
    for r in csv.DictReader(open('rep-combined_empirical_diff_fs.csv')):
        i=int(r['net_num']);k=(int(r['D']),Fraction(r['c']))
        assert i not in source[k]
        source[k][i]=(Decimal(r['fs_diff_mean']),Decimal(r['fs_diff_sd']),float(r['total_inf_prob']))
    ref={(int(r[0]),Fraction(r[1])):tuple(map(int,r[2:])) for r in list(csv.reader(open('supplement/corpus.csv')))[1:]}
    assert ref.keys()==source.keys() and len(ref)==40
    flips=Counter();large_flips=Counter();wrong=Counter();max_wrong=0;zero=0;negative_exceptions=Counter();positive_exceptions=Counter();minimum=1;maximum=0;totals=Counter()
    for key,rows in source.items():
        assert rows.keys()==direct.keys()
        D,c=key
        gaps,target,first=fit(D,float(c))
        a=[first-1]+[0]*11
        for i,(obs,sd,T) in rows.items():
            assert abs(T-target)<1e-11
            n,m,k,d,extra,simple,raw=direct[i]
            def escape(h):
                return math.fsum(count*gaps[j] for j,count in h)/n
            x=escape(simple);y=escape(raw)
            minimum=min(minimum,abs(x),abs(y));maximum=max(maximum,abs(x-y))
            if x*y<0:
                a[-1]+=1
                assert extra>0
                flips[i]+=1;large_flips[(x>0,y>0)]+=1
            assert d>=2
            if d<first:
                a[1]+=1;a[9]+=obs<0;a[10]+=x<0
                if obs<0:
                    positive_exceptions[i]+=1
                    max_wrong=max(max_wrong,float(-100*obs/sd))
                if obs==0:zero+=1
            elif first==2:
                a[2]+=1;a[5]+=obs>0;a[6]+=obs==0;a[7]+=obs*50>sd;a[8]+=obs*25>sd
                if obs>0:wrong[i]+=1
                if obs*50>sd:
                    negative_exceptions[i]+=1
                    assert d==2 and c==Fraction(3,10) and D>=9
            else:a[4]+=1
        assert tuple(a)==ref[key],(key,a,ref[key])
        for j in range(1,len(a)):totals[j]+=a[j]
    print('All 40 rows of corpus.csv match. Totals excluding initial cutoff:',[totals[i] for i in range(1,12)])
    print('Minimum absolute network escape gap',minimum,'maximum absolute adjustment in percentage points',100*maximum)
    print('Distinct networks with escape sign flips:',len(flips),'direction (simple positive, raw positive):',large_flips)
    print('Distinct networks with estimated positives on negative cells:',len(wrong),'all >2SE on sole cactus, c=.30, D=9 to 14')
    print('Number of zero estimates on positive predictions:',zero,'largest magnitude of wrong sign effect in standard errors:',max_wrong)
    assert .45715<100*maximum<.45716
    print('Distinct networks with negative simulations on positive cells:',len(positive_exceptions),'and with positive simulations over two SE on negative cells:',len(negative_exceptions))
if __name__=='__main__':
    d=direct_analysis()
    gap_check(d)
    structural_compare(d)
