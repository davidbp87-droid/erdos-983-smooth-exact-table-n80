# Erdős Problem #983 — exact values of \(f(\pi(n)+t,n)\) for \(12\le n\le 80\), \(t=1,2,3,4\)

**Status: finite partial (exact finite table). Not a complete solution, not
prize-eligible.** The general estimate of \(f(k,n)\) for \(\pi(n)+1<k=o(n)\)
remains open.

## Problem

For \(\pi(n)<k\le n\), \(f(k,n)\) is the smallest integer \(r\) such that every
\(A\subseteq\{1,\dots,n\}\) with \(|A|=k\) admits a set of \(r\) primes such
that more than \(r\) elements of \(A\) are divisible only by primes from that
set. (The element \(1\), having no prime factors, counts for every prime set.)
Erdős Problem #983 asks whether \(2\pi(n^{1/2})-f(\pi(n)+1,n)\to\infty\) and,
in general, to estimate \(f(k,n)\), particularly for \(\pi(n)+1<k=o(n)\).

## Prior work (declared)

- Erdős–Straus (1970) proved
  \(f(\pi(n)+1,n)=2\pi(n^{1/2})+o_A(n^{1/2}/(\log n)^A)\) for every \(A>0\),
  a formula for \(f(cn,n)\), \(0<c<1\), and the upper bound
  \(f(\pi(n)+1,n)\le 2\pi(\sqrt n)+1\) (the latter also formalised in Lean;
  Palomar registration 2026-11-29).
- Liam Price with GPT-5.5 Pro showed (forum, 2026) that
  \(f(\pi(n)+1,n)=2\pi(n^{1/2})+1\) for infinitely many \(n\), answering the
  "tends to infinity" question negatively in that formulation; explanation by
  Nat Sothanaphan, using Pomerance (1979).
- Fahd AfwAllah, Erdős Problem a Day partial submission dated 2026-12-21,
  reviewed 2026-12-22 (PARTIAL): asymptotic transition results for
  \(k=\pi(n)+t\) (Theorem 1 not checked by the reviewer) and an endpoint
  upper-bound formula
  \(f(\pi(n)+1,n)\le R(n)=\min(2s+1,\min_i(\pi(n/p_i)+i-1))\),
  \(s=\pi(\sqrt n)\), \(p_i\) the \(i\)-th prime, whose upper half the reviewer
  checked and whose exact lower half was not checked. The submission disclaims
  priority for the endpoint formula (Price's path construction). The review
  also records that DataCite showed no #983 record from the previous two
  months that they could find.
- No exact finite table of \(f(\pi(n)+t,n)\) was located in the searches below.

## Exact claim

The table in `table983.csv` (certificates in `results983.json`) gives the exact
values of \(f(\pi(n)+t,n)\) for every \(12\le n\le 80\) and \(t\in\{1,2,3,4\}\)
(276 values). In particular, with
\(R(n)=\min(2\pi(\sqrt n)+1,\min_i(\pi(n/p_i)+i-1))\) (\(p_i\) the \(i\)-th
prime, \(i\) 1-indexed):

- \(f(\pi(n)+1,n)=R(n)\) for 66 of the 69 values of \(n\) in \(12\le n\le80\);
- the exceptions are \(n=22,23,24\), where \(f(\pi(n)+1,n)=5=R(n)+1\)
  (witnesses: e.g. \(n=22\), \(A=\{11,13,14,15,17,19,20,21,22\}\), for which
  every 4 primes cover at most 4 elements of \(A\)).

So the endpoint formula \(f(\pi(n)+1,n)\le R(n)\), read literally with
1-indexed \(p_i\) and no further hypothesis, fails at \(n=22,23,24\); this is
presumably an indexing or small-\(n\) hypothesis issue in the formula as
summarised in the review, not a claim against the asymptotic results. For
\(25\le n\le80\) the table is consistent with \(f(\pi(n)+1,n)=R(n)\) exactly.

Sample rows (\(n,\pi(n),f(\pi+1,n),f(\pi+2,n),f(\pi+3,n),f(\pi+4,n),R(n)\)):
\((20,8,4,3,3,3,4)\), \((40,12,6,5,5,4,6)\), \((60,17,7,6,5,5,7)\),
\((80,22,8,7,6,5,8)\). Full table: `table983.csv`.

## Method

Decision form: \(f(k,n)>r\) iff there is \(A\subseteq[n]\), \(|A|=k\), such that
for every set \(P\) of \(r\) primes,
\(\#\{a\in A:\text{prime factors of }a\subseteq P\}\le r\).
Primes \(>n\) are useless in \(P\) (they divide no element of \(A\) except
through \(1\), which is counted anyway), so \(P\) may be restricted to primes
\(\le n\), padding with irrelevant primes if needed.

`compute983.py` (SciPy `milp`, HiGHS) runs a cutting-plane algorithm for
\(r=1,2,\dots\) until infeasibility: a master binary program over
\(x_i\in\{0,1\}\), \(\sum x_i=k\), with one cut
\(\sum_{i:\operatorname{supp}(i)\subseteq P}x_i\le r\) per generated prime set
\(P\); separation over \(P\) is a second MILP maximising the covered count for
the current candidate \(A\). It checkpoints `results983.json` atomically after
every record. For each \((n,t)\) the certificate stores a witness \(A\) for
\(r=f-1\) and the full list of cuts generated at \(r=f\).

## Verification

`verify983.py` is an independent verifier; it does not rerun the generator's
separation MILP:

1. **Lower bound.** For each record it enumerates all prime sets \(P\) with
   \(|P|=f-1\) drawn from primes dividing some witness element (padding with
   irrelevant primes cannot increase the count) and checks the covered count
   is \(\le f-1\). Hence \(f(k,n)>f-1\).
2. **Upper bound.** It checks every stored cut is a set of \(f\) primes and
   solves the single master binary program with those cuts, confirming
   infeasibility. Logic: if \(f(k,n)>f\) there would be \(A\), \(|A|=k\), with
   covered count \(\le f\) for *every* \(P\), \(|P|=f\), in particular for the
   stored cuts; infeasibility excludes this. Hence \(f(k,n)\le f\).
   (The LP relaxation of the cut system is feasible in tested cases, so no
   Farkas/LP-dual certificate is claimed; the upper bound rests on the MILP
   infeasibility check, which any MILP solver can replay from the stored cuts.)
3. **Independent recomputation.** For \(n\le36\) (100 values) it recomputes
   \(f\) from scratch with a second implementation: cutting plane with
   separation by enumeration over prime sets and a different master objective.
4. **Negative controls.** Claiming \(f+1\), a duplicated witness element, a
   composite number in a cut, and dropping all cuts are each rejected.
5. Grid completeness (\(12\le n\le80\), \(t=1..4\)), monotonicity
   \(f(\pi+1,n)\ge f(\pi+2,n)\ge f(\pi+3,n)\ge f(\pi+4,n)\), and the
   \(R(n)\) comparison above are checked.

Run (Python 3, NumPy, SciPy):

```sh
python3 compute983.py            # optional; regenerates/resumes results983.json
python3 verify983.py results983.json   # must end with PASS
```

## Novelty searches (2026-12-26)

Searched on 2026-12-26: Erdős Problems page and Formal Conjectures statement
for #983; Erdős Problem a Day problem page and the AfwAllah submission
(2026-12-21/22) above; Zenodo/DataCite via web search for December 2026 #983
claims (none located; consistent with the review's DataCite note); OEIS for
Erdős #983 / \(f(k,n)\) smooth-prime sequences (no entry for this table
located; the values are small and generic as a bare sequence); general web
search for exact values/tables of \(f(\pi(n)+1,n)\). These searches located the
prior work declared above and no exact finite table. Absence of a located
source is not proof of priority; if an earlier table exists, this package
should be read as an independent confirmation with certificates.

## Caveats

- Finite table only; no asymptotic claim. The \(n=22,23,24\) observation
  concerns the endpoint formula as literally summarised in the cited review.
- Upper-bound certificates are cut lists plus MILP infeasibility, not
  solver-free proofs.
- Not peer reviewed. AI-generated; see `SUBMISSION.md`.
