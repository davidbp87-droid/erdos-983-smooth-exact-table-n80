"""Generator for the exact f(pi(n)+t,n) table, 12<=n<=80, t=1..4.
Cutting-plane method; see README.md. Checkpoints to results983.json
(atomically) after every record, so an interrupted run resumes."""
import json, os, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy import sparse

OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),'results983.json')

def primes_upto(n):
    sieve=[True]*(n+1); ps=[]
    for i in range(2,n+1):
        if sieve[i]:
            ps.append(i)
            step=i
            start=i*i
            if start<=n:
                sieve[start:n+1:step]=[False]*(((n-start)//step)+1)
    return ps

def supp(i,ps):
    return frozenset(p for p in ps if i%p==0)

def exists_A(n,k,r):
    """Return (witness or None, cuts). Witness A, |A|=k, max_P count<=r.
    None iff master MILP infeasible with generated cuts (valid constraints)."""
    ps=primes_upto(n); supps=[supp(i,ps) for i in range(1,n+1)]
    cuts=[]
    for it in range(10000):
        rows=[];cols=[];data=[];ub=[float(k)];lb=[float(k)]
        for i in range(n): rows.append(0);cols.append(i);data.append(1.0)
        for ci,P in enumerate(cuts):
            for i in range(n):
                if supps[i]<=P:
                    rows.append(ci+1);cols.append(i);data.append(1.0)
            ub.append(float(r));lb.append(-np.inf)
        A=sparse.csr_matrix((data,(rows,cols)),shape=(len(ub),n))
        res=milp(np.zeros(n),constraints=LinearConstraint(A,np.array(lb),np.array(ub)),
                 bounds=Bounds(0,1),integrality=np.ones(n),
                 options={'time_limit':120.0})
        if res.x is None:
            assert res.status==2, (n,k,r,res.status,res.message)
            return None,[sorted(P) for P in cuts]
        Aset=[i+1 for i in range(n) if res.x[i]>0.5]
        assert len(Aset)==k
        # separation MILP
        P=len(ps);pidx={p:i for i,p in enumerate(ps)};nv=P+k
        rows=[];cols=[];data=[];lb2=[float(r)];ub2=[float(r)]
        for i in range(P): rows.append(0);cols.append(i);data.append(1.0)
        row=1
        for ai,a in enumerate(Aset):
            for p in supp(a,ps):
                rows+=[row,row];cols+=[P+ai,pidx[p]];data+=[1.0,-1.0]
                lb2.append(-np.inf);ub2.append(0.0);row+=1
        A2=sparse.csr_matrix((data,(rows,cols)),shape=(row,nv))
        c=np.zeros(nv);c[P:]=-1.0
        res2=milp(c,constraints=LinearConstraint(A2,np.array(lb2),np.array(ub2)),
                  bounds=Bounds(0,1),integrality=np.ones(nv),
                  options={'time_limit':120.0})
        assert res2.x is not None and res2.status==0,(n,k,r,res2.status,res2.message)
        maxcnt=int(round(-res2.fun))
        if maxcnt<=r:
            return Aset,[sorted(P) for P in cuts]
        Pstar=frozenset(ps[i] for i in range(P) if res2.x[i]>0.5)
        assert len(Pstar)==r
        cuts.append(Pstar)
    raise RuntimeError('too many iterations')

def endpoint_R(n):
    ps=primes_upto(n); s=len(primes_upto(int(n**0.5)))
    vals=[2*s+1]+[len(primes_upto(n//p))+i for i,p in enumerate(ps[:s])]  # pi(n/p_i)+i-1, 1<=i<=pi(sqrt(n)) (reviewer correction 2026-12-27)
    return min(vals)

def main():
    args=sys.argv[1:]+['12','80','1,2,3,4'][len(sys.argv[1:]):]
    nlo,nhi=int(args[0]),int(args[1]); ts=[int(x) for x in args[2].split(',')]
    records=[]
    if os.path.exists(OUT):
        records=json.load(open(OUT))
    done={(r['n'],r['t']) for r in records}
    for n in range(nlo,nhi+1):
        pi=len(primes_upto(n))
        for t in ts:
            if (n,t) in done: continue
            k=pi+t
            if k>n: continue
            t0=time.time()
            # f decreasing in t and >=1; start r=1 upward (witnesses for all r<f recorded only f-1)
            r=1; witness=None
            while True:
                A,cuts=exists_A(n,k,r)
                if A is None:
                    f=r; upper_cuts=cuts; break
                witness=A; r+=1
                assert r<=pi+1
            if witness is None:  # f=1: r=0 witness, any k-set not containing 1
                witness=list(range(n-k+1,n+1))
            rec={'n':n,'pi':pi,'t':t,'k':k,'f':f,'witness_r_f_minus_1':witness,
                 'upper_cuts_r_f':upper_cuts,'endpoint_R':endpoint_R(n),
                 'seconds':round(time.time()-t0,3)}
            records.append(rec)
            tmp=OUT+'.tmp'
            with open(tmp,'w') as fh: json.dump(records,fh,indent=1)
            os.replace(tmp,OUT)
            print(f"n={n} pi={pi} t={t} k={k} f={f} R={rec['endpoint_R']} cuts={len(upper_cuts)} {rec['seconds']}s",flush=True)
    print('DONE',len(records))
if __name__=='__main__':
    main()
