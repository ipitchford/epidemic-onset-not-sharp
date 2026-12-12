"""Reconstruct the 2,146 largest components and audit the published grid.
This reader is specific to two files at a single SHA-256 verified revision.
It never interprets executable R code. Only aggregated results are exported.
"""
from collections import Counter, defaultdict
from array import array
import csv, hashlib, lzma, struct, sys
from pathlib import Path
from fractions import Fraction as Q
from profile_grid import S,matched,failure
HERE=Path(__file__).resolve().parent
EDGE='496a96b264100ea6120c449c8d0d12df4ab5c8eadb176d6799d150458fc9417a'
GRID='80447f064ad42800373e82eb5191abeb78bde4fde6361a6eeeaf55fa4ac9501f'
def validate(path,sha):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest()!=sha:
        raise ValueError('File does not match pinned revision')
def data(path):
    validate(path,EDGE)
    length=6634423
    with lzma.open(path,'rb') as f:
        # In this exact data.table the first six columns are strings.
        # The last four are XDR integer vectors. Confirm names and offsets.
        f.seek(716660015)
        cols=[]
        for _ in range(4):
            assert f.read(8)==struct.pack('>ii',13,length)
            x=array('i')
            assert x.itemsize==4
            x.frombytes(f.read(4*length))
            if sys.byteorder=='little':x.byteswap()
            cols.append(x)
        trailer=f.read()
        assert len(trailer)==474
        for k in [b'NODE1',b'NODE2',b'netnum',b'value']:
            assert trailer.count(k)==2
    return cols
def study(x,y,ids,values):
    ids_allowed=set(range(1,2079))|set(range(2319,2465))|set(range(2688,2870))
    assert set(ids)==ids_allowed
    sys.setrecursionlimit(100000)
    p=0
    ties=0; excluded=0; retained={}
    for num in sorted(ids_allowed):
        graph=defaultdict(set);seen=set()
        while p<len(ids) and ids[p]==num:
            i,j=sorted((x[p],y[p]));assert i>0
            seen.add((i,j,values[p]))
            graph[i];graph[j]
            if i!=j:graph[i].add(j);graph[j].add(i)
            p+=1
        assert graph
        todo=set(graph);comps=[]
        while todo:
            stack=[todo.pop()];group=set(stack)
            while stack:
                a=stack.pop()
                for b in graph[a]:
                    if b not in group:
                        group.add(b);stack.append(b);todo.remove(b)
            comps.append(group)
        A=max(comps,key=len)
        if len(A)<40:
            excluded+=1;continue
        if sum(len(g)==len(A) for g in comps)!=1:
            ties+=1
            raise ValueError('Tie in largest retained component')
        n=len(A);m=sum(len(graph[i]) for i in A)//2
        deg=max(len(graph[i]) for i in A)
        # DFS low links. For a deleted v, each child w with low[w]>=tin[v]
        # provides a separate component. Its count is one plus each further
        # edge back to v. All unseparated neighbours belong to one component.
        tin={};back=Counter();D=0
        def search(v,parent):
            nonlocal D
            tin[v]=low=len(tin)
            remainder=len(graph[v])
            for w in graph[v]:
                if w==parent:continue
                if w not in tin:
                    start=back[v]
                    val=search(w,v)
                    low=min(low,val)
                    if val>=tin[v]:
                        t=1+back[v]-start
                        D=max(D,t);remainder-=t
                elif tin[w]<tin[v]:
                    low=min(low,tin[w]);back[w]+=1
            D=max(D,remainder)
            return low
        search(min(A),None)
        assert len(tin)==n and 1<=D<=deg and (D==1)==(m==n-1)
        simple=Counter(len(graph[i]) for i in A)
        raw=Counter()
        for a,b,v in seen:
            if a in A:
                raw[a]+=1;raw[b]+=1
        delta=sum(raw.values())//2-m
        assert delta==sum(i==j and i in A for i,j,v in seen)
        retained[num]=(n,m,deg,D,delta,tuple(sorted(simple.items())),tuple(sorted(Counter(raw.values()).items())))
    assert p==len(ids)
    print('Edge records, candidate IDs, too small, retained, retained ties:',p,len(ids_allowed),excluded,len(retained),ties)
    print('Excess records (all loops) among retained components after unique weighted tuples:',sum(z[4] for z in retained.values()),"affected networks",sum(z[4]>0 for z in retained.values()))
    print('Retained n range:',min(z[0] for z in retained.values()),max(z[0] for z in retained.values()))
    print('Distribution of D1:',dict(sorted(Counter(z[3] for z in retained.values()).items())))
    print('D1 smaller than degree:',sum(z[3]<z[2] for z in retained.values()))
    return retained
def powers(v,D,maximum):
    # Failure given L>=1, apart from common mass and denominator:
    # sum_i w_i product_{j<=i} (1-q_j)^d. At the last age all survivors remain.
    a=b=S; lows=[]; highs=[];weights=[];N=len(v[0])
    for i,(x,y) in enumerate(zip(*v)):
        a=a*(S-y)//S;b=-(-b*(S-x)//S)
        lows.append(a);highs.append(b)
        weights.append((D-1)**i*D**max(0,N-i-2))
    assert sum(weights)==D**(N-1)
    out=[(0,0),(0,0)] # d=0 and 1 gaps are identically zero at exact matching
    l=lows[:];h=highs[:]
    for d in range(2,maximum+1):
        l=[a*b//S for a,b in zip(l,lows)]
        h=[-(-a*b//S) for a,b in zip(h,highs)]
        out.append((sum(a*b for a,b in zip(weights,l)),sum(a*b for a,b in zip(weights,h))))
    return out

def main(edges,grid):
    validate(grid,GRID)
    networks=study(*data(edges))
    cells=defaultdict(dict)
    for r in csv.DictReader(open(grid,newline='')):
        num=int(r['net_num']);key=(int(r['D']),Q(r['c']))
        assert num in networks and num not in cells[key]
        cells[key][num]=(Q(r['fs_diff_mean']),Q(r['fs_diff_sd']),Q(r['total_inf_prob']))
    assert len(networks)==2146 and len(cells)==40
    assert set(cells)=={(D,Q(i,20)) for D in range(7,15) for i in range(2,7)}
    tot=Counter()
    maximum=max(z[6][-1][0] for z in networks.values())
    sensitivity=Q(0);min_sensitivity=Q(0);most=Q(0);mcz=0
    with (HERE/'topology_counts.csv').open('w',newline='') as file:
        wr=csv.writer(file);wr.writerow(['n','edges','degree','D1','extra_edges','multiplicity'])
        for k,v in sorted(Counter(z[:5] for z in networks.values()).items()):wr.writerow(list(k)+[v])
    with (HERE/'corpus.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('D c positive_through positive negative equal undecided mc_positive_on_negative mc_zero_on_negative mc_positive_above_2se_on_negative mc_positive_above_4se_on_negative positive_mc_negative positive_escape_negative escape_sign_changes'.split())
        for (D,c),rows in sorted(cells.items()):
            assert set(rows)==set(networks)
            _,C,F=matched(c,D,199)
            A=failure(C,D);B=failure(F,D)
            first=next(i for i in range(2,8) if A[i][1]<B[i][0])
            assert all(A[i][0]>B[i][1] for i in range(2,first))
            ts=Counter()
            P=powers(C,D,maximum);Z=powers(F,D,maximum)
            gap=[(a-d,b-c0) for (a,b),(c0,d) in zip(P,Z)]
            norm=Q(2*D-1,2*S*D**199)
            for j in range(2,8):
                assert gap[j][0]*norm<=Q(A[j][1]-B[j][0],S) and gap[j][1]*norm>=Q(A[j][0]-B[j][1],S)
            assert all(gap[j][1]<0 for j in range(first,maximum+1))
            def escape(hist):
                lower=sum(k*gap[d][0] for d,k in hist)
                upper=sum(k*gap[d][1] for d,k in hist)
                assert lower>0 or upper<0
                return lower,upper
            for i,(obs,sd,t) in rows.items():
                assert abs(t-(1-Q(A[1][0],S)))<Q(1,10**11)
                n,m,deg,order,extra,simp,raw=networks[i]
                x,y=escape(simp)
                if extra:
                    a,b=escape(raw)
                    ts['flip']+=int((a>0)!=(x>0))
                    sensitivity=max(sensitivity,norm*max(abs(a-y),abs(b-x))/n)
                    min_sensitivity=max(min_sensitivity,norm*max(0,a-y,x-b)/n)
                if order==1:ts['equal']+=1
                elif first==2:
                    ts['neg']+=1
                    ts['mcpos']+=int(obs>0);ts['mczero']+=int(obs==0)
                    ts['mc2']+=int(obs>2*sd/100)
                    ts['mc4']+=int(obs>4*sd/100)
                elif order<first:
                    ts['pos']+=1
                    ts['mcneg']+=int(obs<0)
                    mcz+=int(obs==0)
                    if obs<0:most=max(most,-100*obs/sd)
                    ts['escneg']+=int(y<0)
                else:ts['unknown']+=1
            w.writerow([D,str(c),first-1]+[ts[k] for k in ('pos','neg','equal','unknown','mcpos','mczero','mc2','mc4','mcneg','escneg','flip')])
            tot.update(ts)
    print('Grid totals on the 199-age model without calendar deadline. mcpos, mczero, mc2 and mc4 use negative predictions. mcneg uses positive predictions.')
    print(dict(tot))
    print('Zero estimates among positive predictions and largest wrong-sign standardised magnitude',mcz,float(most))
    print('Maximum absolute change in escape gap, lower bound in percentage points',float(100*min_sensitivity))
    assert Q(45715,10**7)<min_sensitivity<=sensitivity<Q(45716,10**7)
    print('Maximum absolute change in escape gap due to simplification, upper bound in percentage points',float(100*sensitivity))
if __name__=='__main__':main(*sys.argv[1:])

