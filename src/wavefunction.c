/*
 * wavefunction.c
 *
 *  Created on: Nov 15, 2014
 *      Author: vayadi
 */

#include "wavefunction.h"

void sphericalToCylindrical(complex double *Phi, complex double *Psi) {
	for (int i = 1; i < gridR; i++) {
		for (int j = -gridR + 1; j < gridR; j++) {
			double r = dr * sqrt(0. + i * i + j * j);
			int zIndex = j + gridR - 1;
			Psi[i + gridR * zIndex] = 0;
			if (r > 0 && r < R) {
				int k = r / dr; k--;
				double cosTheta = j * dr / r;
				double psi;

				for (int l = 0; l < gridL; l++) {
					psi = Phi[k + gridR * l] / r_[k];
					psi += (Phi[(k + 1) + gridR * l] / r_[k + 1]
					      - (Phi[k + gridR * l]) / r_[k] ) * (r - r_[k]) / dr;
					psi	*= Y_l0(l, cosTheta);
					Psi[i + gridR * zIndex] += psi;
				}

			}
		}
	}
}

void nrerror(char *error_text) {
	fprintf(stderr, "Numerical Recipes run-time error...\n");
	fprintf(stderr, "%s\n", error_text);
	fprintf(stderr, "...now exiting to system...\n");
	exit(1);
}

double plgndr(int l, int m, double x) {
	double fact,pll,pmm,pmmp1,somx2;
	int i,ll;
	void nrerror();

	if (m < 0 || m > l || fabs(x) > 1.0)
		nrerror("Bad arguments in routine PLGNDR");
	pmm=1.0;
	if (m > 0) {
		somx2=sqrt((1.0-x)*(1.0+x));
		fact=1.0;
		for (i=1;i<=m;i++) {
			pmm *= -fact*somx2;
			fact += 2.0;
		}
	}
	if (l == m)
		return pmm;
	else {
		pmmp1=x*(2*m+1)*pmm;
		if (l == (m+1))
			return pmmp1;
		else {
			for (ll=(m+2);ll<=l;ll++) {
				pll=(x*(2*ll-1)*pmmp1-(ll+m-1)*pmm)/(ll-m);
				pmm=pmmp1;
				pmmp1=pll;
			}
			return pll;
		}
	}
}

double Y_l0(int l, double cosTheta) {
	return sqrt((2. * l + 1.) / (4. * M_PI)) * plgndr(l, 0, cosTheta);
}
