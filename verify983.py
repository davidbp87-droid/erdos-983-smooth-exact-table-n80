"""Independent verifier for results983.json.
Lower bound: enumerate all prime sets P, |P|=f-1 (restricted to primes dividing
some witness element, plus padding argument), check smooth count <= f-1.
Upper bound: check every supplied cut is a set of f primes and that the master
binary program (sum x = k; for each cut P, sum_{supp(i) subseteq P} x_i <= f)
is infeasible, solved here as a single MILP per record (scipy/HiGHS).
Logic: if f(k,n) > f there would be A, |A|=k, with count_P(A) <= f for ALL
P with |P|=f, in particular for the cuts; infeasibility excludes this."""
import json, sys, copy, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

def primes_upto(n):
    sieve=[True]*(n+1); ps=[]
    for i in range(2,n+1):
        if sieve[i]:
            ps.append(i)
            for j in range(i*i,n+1,i): sieve[j]=False
    return ps

def supp(i,ps): return frozenset(p for p in ps if i%p==0)

def endpoint_R(n):
    ps=primes_upto(n); s=len(primes_upto(int(n**0.5)))
    return min([2*s+1]+[len(primes_upto(n//p))+i for i,p in enumerate(ps[:s])])  # 1<=i<=pi(sqrt(n))

def check_witness(rec):
    n,k,f,A=rec['n'],rec['k'],rec['f'],rec['witness_r_f_minus_1']
    r=f-1
    assert len(A)==k and len(set(A))==k and all(1<=a<=n for a in A), rec
    ps=primes_upto(n); supps=[supp(a,ps) for a in A]
    U=sorted(set().union(*supps)) if supps else []
    if len(U)<=r:
        # P can cover all supports: count=k>r unless k<=r
        assert k<=r, ('witness covered',rec)
        return k
    maxcnt=0
    for P in itertools.combinations(U,r):
        P=set(P)
        cnt=sum(1 for s in supps if s<=P)
        if cnt>maxcnt: maxcnt=cnt
        assert cnt<=r, ('witness fails',rec,P,cnt)
    return maxcnt

def check_upper(rec):
    n,k,f,cuts=rec['n'],rec['k'],rec['f'],rec['upper_cuts_r_f']
    ps=set(primes_upto(n)); allps=primes_upto(n)
    supps=[supp(i,allps) for i in range(1,n+1)]
    for P in cuts:
        assert len(P)==f and len(set(P))==f and all(p in ps for p in P), ('bad cut',rec,P)
    rows=[];cols=[];data=[];ub=[float(k)];lb=[float(k)]
    for i in range(n): rows.append(0);cols.append(i);data.append(1.0)
    for ci,P in enumerate(cuts):
        P=set(P)
        for i in range(n):
            if supps[i]<=P:
                rows.append(ci+1);cols.append(i);data.append(1.0)
        ub.append(float(f));lb.append(-np.inf)
    A=sparse.csr_matrix((data,(rows,cols)),shape=(len(ub),n))
    res=milp(np.zeros(n),constraints=LinearConstraint(A,np.array(lb),np.array(ub)),
             bounds=Bounds(0,1),integrality=np.ones(n),options={'time_limit':120.0})
    assert res.x is None and res.status==2, ('upper not infeasible',rec,res.status)
    return len(cuts)

def check_record(rec):
    n,t=rec['n'],rec['t']
    assert rec['pi']==len(primes_upto(n))
    assert rec['k']==rec['pi']+t
    assert rec['endpoint_R']==endpoint_R(n)
    assert rec['f']>=1
    mc=check_witness(rec)
    nc=check_upper(rec)
    return mc,nc

def independent_f(n,k):
    """Second implementation: cutting plane with separation by enumeration
    over prime sets (generator used a separation MILP), different master
    objective. Returns exact f(k,n)."""
    ps=primes_upto(n); supps=[supp(i,ps) for i in range(1,n+1)]
    r=1
    while True:
        cuts=[]
        while True:
            rows=[];cols=[];data=[];ub=[float(k)];lb=[float(k)]
            for i in range(n): rows.append(0);cols.append(i);data.append(1.0)
            for ci,P in enumerate(cuts):
                for i in range(n):
                    if supps[i]<=P:
                        rows.append(ci+1);cols.append(i);data.append(1.0)
                ub.append(float(r));lb.append(-np.inf)
            A=sparse.csr_matrix((data,(rows,cols)),shape=(len(ub),n))
            w=np.array([float(i+1) for i in range(n)])  # different objective
            res=milp(w,constraints=LinearConstraint(A,np.array(lb),np.array(ub)),
                     bounds=Bounds(0,1),integrality=np.ones(n),options={'time_limit':120.0})
            if res.x is None:
                assert res.status==2
                return r
            Aset=[i for i in range(n) if res.x[i]>0.5]
            assert len(Aset)==k
            U=sorted(set().union(*[supps[i] for i in Aset]))
            if len(U)<=r:
                maxcnt=k; bestP=set(U)
            else:
                maxcnt=-1; bestP=None
                for P in itertools.combinations(U,r):
                    P=set(P); cnt=sum(1 for i in Aset if supps[i]<=P)
                    if cnt>maxcnt: maxcnt=cnt; bestP=P
            if maxcnt<=r:
                break  # witness at this r; try r+1
            cuts.append(bestP)
        r+=1

def independent_small(records,nmax=36):
    cnt=0
    for rec in records:
        if rec['n']<=nmax:
            f2=independent_f(rec['n'],rec['k'])
            assert f2==rec['f'],('independent mismatch',rec,f2)
            cnt+=1
    print(f'independent recomputation (enumeration separation) n<={nmax}: OK ({cnt} values)')

def self_test(records):
    rec=copy.deepcopy(records[-1])
    # tamper f upward: cuts have wrong size
    bad=copy.deepcopy(rec); bad['f']+=1
    try:
        check_record(bad); print('SELF-TEST FAIL f+1 accepted'); return False
    except AssertionError: print('negative control 1 (f+1): correctly rejected')
    # tamper witness: replace an element by 1 (smooth for every P) repeatedly may still pass;
    # instead duplicate element -> format check must reject
    bad=copy.deepcopy(rec); bad['witness_r_f_minus_1'][0]=bad['witness_r_f_minus_1'][1]
    try:
        check_record(bad); print('SELF-TEST FAIL duplicate witness accepted'); return False
    except AssertionError: print('negative control 2 (duplicate witness element): correctly rejected')
    # tamper a cut prime to a composite
    bad=copy.deepcopy(rec)
    if bad['upper_cuts_r_f']:
        bad['upper_cuts_r_f'][0][0]=4
        try:
            check_record(bad); print('SELF-TEST FAIL composite cut accepted'); return False
        except AssertionError: print('negative control 3 (composite in cut): correctly rejected')
    # drop all cuts: upper bound must become feasible (unless k<=f)
    bad=copy.deepcopy(rec); bad['upper_cuts_r_f']=[]
    try:
        check_record(bad); print('SELF-TEST FAIL empty cuts accepted'); return False
    except AssertionError: print('negative control 4 (no cuts): correctly rejected')
    return True

def main():
    path=sys.argv[1] if len(sys.argv)>1 else 'results983.json'
    records=json.load(open(path))
    records.sort(key=lambda r:(r['n'],r['t']))
    # completeness of grid
    expect={(n,t) for n in range(12,81) for t in (1,2,3,4)}
    got={(r['n'],r['t']) for r in records}
    assert got==expect, ('grid mismatch',sorted(expect-got)[:10],sorted(got-expect)[:10])
    for rec in records:
        mc,nc=check_record(rec)
    print(f'all {len(records)} records: witness + upper-cut infeasibility OK')
    # monotonicity in t and endpoint comparison
    by={}
    for r in records: by.setdefault(r['n'],{})[r['t']]=r['f']
    for n,d in by.items():
        assert d[1]>=d[2]>=d[3]>=d[4],(n,d)
    eq=[n for n,d in by.items() if d[1]==endpoint_R(n)]
    print(f'f(pi(n)+1,n)=R(n) for {len(eq)} of {len(by)} n in 12..80; exceptions:',
          [(n,by[n][1],endpoint_R(n)) for n in sorted(by) if n not in eq])
    independent_small(records,36)
    assert self_test(records)
    print('PASS')
if __name__=='__main__':
    main()
