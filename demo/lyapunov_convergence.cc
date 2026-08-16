/*
 * Demo: convergence of the transfer-matrix Lyapunov exponents.
 *
 * Propagates the honeycomb-ribbon transfer matrix and logs the running Lyapunov
 * estimates gamma_j(N) as a function of the number of slices N.  With the
 * accumulator correctly initialized once, the estimates converge to constants
 * (the true Lyapunov exponents) as N grows -- in contrast to the original 2011
 * code, whose re-zeroed accumulator made the estimate decay as 1/N.
 *
 * Usage:  ./lyapunov_convergence [m] [n] [s] [W]   (defaults 16 4000 10 1)
 * Output: rows "N  gamma_0 ... gamma_{m-1}  xi"  ->  lyapunov_convergence.dat
 *
 * Author: Arash Bellafard
 */

#include "../src/honeycomb.hpp"

int main(int argc, char **argv)
{
	int  m = (argc > 1) ? atoi(argv[1]) : 16;
	long n = (argc > 2) ? atol(argv[2]) : 4000;
	int  s = (argc > 3) ? atoi(argv[3]) : 10;
	double W = (argc > 4) ? atof(argv[4]) : 1.0;

	srand48(20110114);

	Honeycomb hc(m, n, s);
	FILE *fp = fopen("lyapunov_convergence.dat", "w");
	fprintf(fp, "# N(slices)\tgamma_0..gamma_%d\txi   (m=%d, W=%g)\n", m - 1, m, W);
	hc.runLogged(W, fp);
	fclose(fp);

	printf("wrote lyapunov_convergence.dat  (m=%d, n=%ld, s=%d, W=%g)\n", m, n, s, W);
	return 0;
}
