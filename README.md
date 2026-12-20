# Log-concavity of commuting triples in symmetric groups

**Metehan Turan**, Yıldız Technical University, Istanbul

*Log-concavity and the Bessenrodt–Ono inequality for commuting triples in symmetric groups* (preprint, 18 December 2026)

Let $N_3(n)$ be the number of ordered triples of pairwise commuting permutations in $S_n$, divided by $n!$. Numerical work of Abdesselam, Heim and Neuhauser led to the conjecture that $N_3(n)$ is log-concave for $n \ge 22$.

Main results:

- **Log-concavity.** $N_3(n)^2 > N_3(n-1)N_3(n+1)$ holds exactly for the positive integers $n$ other than $1, 3, \dots, 21$ (Theorem 1.1).
- **Bessenrodt–Ono inequality.** $N_3(a)N_3(b) > N_3(a+b)$ for all integers $a, b \ge 2$ apart from the seven pairs $(2,2), (2,3), (2,4), (2,5), (3,3), (3,4), (3,5)$ (Theorem 1.2).
- **Explicit analytic bound.** Log-concavity for $n \ge 10^5$ without computer assistance (Theorem 1.3). A weighted second difference is written as one integral over the circle through the exact saddle point, and the integrand is bounded term by term. No asymptotic expansion is used.

## Files

- `n3_log_concavity.pdf`: the paper
- `n3_log_concavity.tex`: LaTeX source (compiles with `pdflatex` or `tectonic`)
- `scripts/n3_exact.c`: exact computation of $N_3(n)$ with GMP and the check of strict log-concavity for $n < 2\cdot 10^5$ (Section 6)
- `scripts/n3_exact_200000_output.txt`: output of `./n3_exact 200000`
- `scripts/table_and_bo.py`: exact checks of Table 1 and the finite cases in Section 2 (standard library only)

## Running the checks

```sh
cd scripts
clang -O2 -o n3_exact n3_exact.c -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp
./n3_exact 200000        # about 18 minutes on one core
python3 table_and_bo.py
```
