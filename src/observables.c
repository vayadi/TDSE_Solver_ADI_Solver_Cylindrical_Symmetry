/*
 * observables.c
 *
 *  Created on: Oct 28, 2014
 *      Author: vayadi
 */

#include "observables.h"

double NormSquare(complex double *Phi) {
	int i, l;
	double sum = 0;

	#pragma omp parallel for default(shared) private(i, l) reduction(+:sum) num_threads(2)
	for (i = 0; i < gridR; i++) {
		for (l = 0; l < gridL; l++) {
			sum += cabs(Phi[i + gridR * l]) * cabs(Phi[i + gridR * l]);
		}
	}
	return sum;
}

double Z(complex double *Phi) {
	int i, l;
	double z = 0;

	#pragma omp parallel for default(shared) private(i, l) reduction(+:z) num_threads(2)
	for (i = 0; i < gridR; i++) {
		for (l = 0; l < gridL - 1; l++) {
			z += 2 * creal(conj(Phi[i + gridR * (l + 1)]) * Phi[i + gridR * l]) * c_[l] * r_[i];
		}
	}
	return z;
}

double E(complex double *Phi, complex double *H00) {
	double energy = 0; complex double cSum = 0;
	complex double *H0 = alloc2dColMajor(gridR, gridR); complex double *H0Phi = alloc2dColMajor(gridR, gridL);
	complex double *indexPhi = Phi, *indexH0Phi = H0Phi;

	for (int l = 0; l < gridL; l++) {
		if (l == 0) {
			copyColMajorMatrix(H0, H00, gridR); //Should be
		} else {
			copyColMajorMatrix(H0, H00, gridR);
			for (int i = 0; i < gridR; i++)
				H0[i + gridR * i] += l * (l + 1.) / (2. * r_[i] * r_[i]);
		}
		char TRANS = 'N'; int M = gridR, N = gridR, LDA = M, INCX = 1, INCY = 1; complex double ALPHA = 1., BETA = 0.;
		zgemv_(&TRANS, &M, &N, &ALPHA, H0, &LDA, indexPhi, &INCX, &BETA, indexH0Phi, &INCY);
		indexPhi += gridR; indexH0Phi += gridR;
	}

	int i, l;
	#pragma omp parallel for default(shared) private(i, l) reduction(+:cSum) num_threads(2)
	for (i = 0; i < gridR; i++) {
		for (l = 0; l < gridL; l++) {
			cSum += conj(Phi[i + gridR * l]) * H0Phi[i + gridR * l];
		}
	}
	energy = creal(cSum);
	free(H0); free(H0Phi);
	return energy;
}

double Efast(complex double *Phi) {
	double energy = 0; complex double cSum = 0;
	complex double *tmp = alloc2dColMajor(gridR, gridR);
	complex double *H0Phi = alloc2dColMajor(gridR, gridL); //complex double *PhiTmp = alloc2dColMajor(gridR, gridL);
	complex double *aM2 = alloc1dVector(gridR); complex double *bM2 = alloc1dVector(gridR); complex double *cM2 = alloc1dVector(gridR);
	complex double *aD2 = alloc1dVector(gridR); complex double *bD2 = alloc1dVector(gridR); complex double *cD2 = alloc1dVector(gridR);
	complex double *aV = alloc1dVector(gridR); complex double *bV = alloc1dVector(gridR); complex double *cV = alloc1dVector(gridR);

	setM2(tmp);
	tridiagonalMatrixToTridiagonalVectors(tmp, aM2, bM2, cM2, gridR);
	setD2(tmp);
	tridiagonalMatrixToTridiagonalVectors(tmp, aD2, bD2, cD2, gridR);

	complex double *indexPhi = Phi, *indexH0Phi = H0Phi;

	for (int l = 0; l < gridL; l++) {
		int i;
		char TRANS = 'N'; int N = gridR, NRHS = 1, LDX = gridR, LDB = gridR, INFO;
		double ALPHA = 1.0, BETA = 0.;
		zlagtm_(&TRANS, &N, &NRHS, &ALPHA,
				aD2 + 1, bD2, cD2,
				indexPhi, &LDX, &BETA, indexH0Phi, &LDB);
		//a,b,c are changed by zgtsv!!!
		#pragma omp parallel for default(shared) private(i) num_threads(2)
		for (i = 0; i < gridR; i++) {
			aV[i] = aM2[i]; bV[i] = bM2[i]; cV[i] = cM2[i];
		}
		zgtsv_(&N, &NRHS,
				aV + 1, bV, cV,
				indexH0Phi, &LDB, &INFO);

		tmp[0] = 0; tmp[0 + gridR] = 0;

		#pragma omp parallel for default(shared) private(i) num_threads(2)
		for (i = 1; i < gridR - 1; i++) {
			tmp[i + gridR * (i - 1)] = 0; tmp[i + gridR * i] = 0; tmp[i + gridR * (i + 1)] = 0;
		}
		tmp[gridR - 1 + gridR * (gridR - 2)] = 0; tmp[gridR - 1 + gridR * (gridR - 1)] = 0;

		addRadialPotential(tmp, l);
		tridiagonalMatrixToTridiagonalVectors(tmp, aV, bV, cV, gridR);

		BETA = 1.0;
		zlagtm_(&TRANS, &N, &NRHS, &ALPHA,
				aV + 1, bV, cV,
				indexPhi, &LDX, &BETA, indexH0Phi, &LDB );
		indexPhi += gridR; indexH0Phi += gridR;
	}

	int i, l;
	#pragma omp parallel for default(shared) private(i, l) reduction(+:cSum) num_threads(2)
	for (i = 0; i < gridR; i++) {
		for (l = 0; l < gridL; l++) {
			cSum += conj(Phi[i + gridR * l]) * H0Phi[i + gridR * l];
		}
	}
	energy = creal(cSum);
	free(aD2); free(bD2); free(cD2);
	free(aM2); free(bM2); free(cM2);
	free(aV); free(bV); free(cV);
	free(tmp); free(H0Phi);
	return energy;
}


//energy M_2^-1 Δ_2 + V

/*
 * #pragma omp parallel for      \
  default(shared) private(i)  \
  schedule(static,chunk)      \
  reduction(+:result)
 */
