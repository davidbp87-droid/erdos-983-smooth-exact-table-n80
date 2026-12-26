# Submission — Erdős Problem #983 (finite partial)

**Claim.** Exact values of \(f(\pi(n)+t,n)\) for every \(12\le n\le80\) and
\(t\in\{1,2,3,4\}\) (276 values; `table983.csv`, certificates in
`results983.json`: a witness set for \(r=f-1\) and a cut list whose master
binary program is infeasible at \(r=f\), verified independently by
`verify983.py` with enumeration separation recomputation for \(n\le36\) and
negative controls). In particular \(f(\pi(n)+1,n)=R(n)=
\min(2\pi(\sqrt n)+1,\min_i(\pi(n/p_i)+i-1))\) for \(25\le n\le80\) (and for
\(12\le n\le21\)), with exceptions \(n=22,23,24\) where
\(f(\pi(n)+1,n)=5=R(n)+1\) under 1-indexed \(p_i\). This is a finite partial
result only: not a complete solution of #983 and not prize-eligible. Prior
work (Erdős–Straus; Price/GPT-5.5 Pro; AfwAllah's 2026-12-21 partial
submission) and novelty searches (2026-12-26) are declared in `README.md`.

**Author / signature:** David Balsa <davidbp87@gmail.com>

**Publication consent:** yes.

**AI disclosure:** This work was produced by Muse (Meta) Spark 1.3, an AI
system, under David Balsa's authorisation. David Balsa authorised the work and
the submission but did not personally check the mathematics.

**Peer review:** Not peer reviewed.

Repository: https://github.com/davidbp87-droid/erdos-983-smooth-exact-table-n80
