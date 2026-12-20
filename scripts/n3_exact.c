/* Exact computation of N_3(n) (OEIS A061256) by the recurrence
 *   n N(n) = sum_{k=1}^n c(k) N(n-k),  c(k) = sum_{d|k} d sigma(d),
 * with GMP integers, and an exact check of strict log-concavity
 *   N(n)^2 > N(n-1) N(n+1)
 * for 1 <= n <= M-1.  Also checks that every division is exact.
 *
 * Build: clang -O2 -o n3_exact n3_exact.c -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp
 * Run:   ./n3_exact M   (prints failures, progress, and the normalized margin
 *                        (N(n)^2/(N(n-1)N(n+1)) - 1) n^{4/3} at sample points)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <gmp.h>

int main(int argc, char **argv) {
  long M = argc > 1 ? atol(argv[1]) : 1000;
  unsigned long *sig = calloc(M + 2, sizeof *sig), *c = calloc(M + 2, sizeof *c);
  for (long d = 1; d <= M + 1; d++)
    for (long k = d; k <= M + 1; k += d) sig[k] += d;
  for (long d = 1; d <= M + 1; d++) {
    unsigned long w = (unsigned long)d * sig[d];
    for (long k = d; k <= M + 1; k += d) {
      if (c[k] > ~0UL - w) { fprintf(stderr, "c overflow at %ld\n", k); return 1; }
      c[k] += w;
    }
  }
  mpz_t *N = malloc((M + 2) * sizeof *N);
  mpz_t s, lhs, rhs, diff;
  mpz_inits(s, lhs, rhs, diff, NULL);
  mpz_init_set_ui(N[0], 1);
  long fails = 0, lastfail = -1;
  for (long n = 1; n <= M + 1; n++) {
    mpz_set_ui(s, 0);
    for (long k = 1; k <= n; k++) mpz_addmul_ui(s, N[n - k], c[k]);
    if (!mpz_divisible_ui_p(s, n)) { printf("INEXACT at n=%ld\n", n); return 1; }
    mpz_init(N[n]);
    mpz_divexact_ui(N[n], s, n);
    long m = n - 1; /* check log-concavity at m >= 1 */
    if (m >= 1) {
      mpz_mul(lhs, N[m], N[m]);
      mpz_mul(rhs, N[m - 1], N[m + 1]);
      int cmp = mpz_cmp(lhs, rhs);
      if (cmp <= 0) { fails++; lastfail = m; printf("not strictly log-concave at n=%ld (cmp=%d)\n", m, cmp); }
      if (m % 10000 == 0 || m == 100 || m == 1000 || m == M) {
        mpz_sub(diff, lhs, rhs);
        /* margin = diff/rhs as a double, via exponents */
        long e1, e2;
        double d1 = mpz_get_d_2exp(&e1, diff), d2 = mpz_get_d_2exp(&e2, rhs);
        double margin = d1 / d2 * ldexp(1.0, (int)(e1 - e2));
        printf("n=%ld bits(N)=%zu margin*n^(4/3)=%.6f\n", m, mpz_sizeinbase(N[m], 2),
               margin * pow((double)m, 4.0 / 3.0));
        fflush(stdout);
      }
    }
  }
  printf("DONE M=%ld: strict log-concavity fails at %ld values of n in [1,%ld], last failure n=%ld\n",
         M, fails, M, lastfail);
  /* print N(n) for a few n as a cross-check */
  gmp_printf("N(10)=%Zd N(20)=%Zd N(100)=%Zd\n", N[10], N[20], N[100 <= M ? 100 : 10]);
  return 0;
}
