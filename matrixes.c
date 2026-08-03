/*
 * matrixes.c
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */

#include "matrixes.h"

void setD2(complex double *D2) {
	double dr2 = dr * dr;

	D2[0 + gridR * 0] = (-2.) / dr2;
	D2[0 + gridR * (1)] = 1. / dr2;

	for (int i = 1; i < gridR - 1; i++) {
		D2[i + gridR * (i - 1)] = 1. / dr2;
		D2[i + gridR * i] = (-2.) / dr2;
		D2[i + gridR * (i + 1)] = 1. / dr2;
	}

	D2[(gridR - 1) + gridR * (gridR - 2)] = 1. / dr2;
	D2[(gridR - 1) + gridR * (gridR - 1)] = (-2.) / dr2;

	D2[0 + 0] = ( -2. / dr2) * ( 1. - dr / (12. - 10. * dr));
}

void setM2(complex double *M2) {
	M2[0 + gridR * 0] = (-1./6.) * 10.;
	M2[0 + gridR * (1)] = (-1./6.) * 1.;

	for (int i = 1; i < gridR - 1; i++) {
		M2[i + gridR * (i - 1)] = (-1./6.) * 1.;
		M2[i + gridR * i] = (-1./6.) * 10.;
		M2[i + gridR * (i + 1)] = (-1./6.) * 1.;
	}

	M2[(gridR - 1) + gridR * (gridR - 2)] = (-1./6.) * 1.;
	M2[(gridR - 1) + gridR * (gridR - 1)] = (-1./6.) * 10.;

	M2[0 + gridR * 0] = (-2.) * (1. + ( -2. / 12.) * ( 1. - dr / (12. - 10. * dr)));
}

void addRadialPotential(complex double *H, int l) {
	double RAbs = .9 * R;
	for (int i = 0; i < gridR; i++) {
		H[i + gridR * i] += l * (l + 1.) / (2. * r_[i] * r_[i]) - 1. / (r_[i]);
		//if (r_i > RAbs) {H[i + gridR * i] += I * VImag * pow(((r_i - dr / 2. - RAbs) / (R - RAbs)), 16.); }
	}
}

void invertMatrix(complex double *A, int N) {
    int *IPIV = (int*)malloc((N + 1) * sizeof(int)); int LWORK = N*N; int INFO;
    complex double *WORK = (complex double*)malloc(LWORK * sizeof(complex double));

    zgetrf_(&N, &N, A, &N, IPIV, &INFO);
    zgetri_(&N , A, &N, IPIV, WORK, &LWORK, &INFO);

    free(IPIV); free(WORK);
}

void printColMajorMatrixTopLeftBlock(complex double *A, int N, int m) {
	if (m > N) return;
	for (int i = 0; i < m; i++) {
		for (int j = 0; j < m; j++) { printf("%f + %fI ", creal(A[i + N * j]), cimag(A[i + N * j])); }
		printf("\n");
	}
}

void setHAtomSecondOrder(complex double *HAtom, int l) {
	setD2(HAtom);
	for (int i = 0; i < gridR * gridR; i++) {
		HAtom[i] /= -2.;
	}
	addRadialPotential(HAtom, l); //E = -0.495098 -0.124689
}


void setHAtom(complex double *HAtom, int l) {
	complex double *D2 = alloc2dColMajor(gridR, gridR); //complex double *TMP = alloc2dColMajor(gridR, gridR);
	complex double *M2 = alloc2dColMajor(gridR, gridR); complex double *M2Inverse = alloc2dColMajor(gridR, gridR);

	setD2(D2); setM2(M2);
	copyColMajorMatrix(M2Inverse, M2, gridR);
	invertMatrix(M2Inverse, gridR);

	char TRANSA = 'N', TRANSB = 'N'; int GRID = gridR; complex double ALPHA = -2.*(-1./2.), BETA = 0.;
	zgemm_(&TRANSA, &TRANSB, &GRID, &GRID, &GRID, &ALPHA, M2Inverse, &GRID, D2, &GRID, &BETA, HAtom, &GRID);

	addRadialPotential(HAtom, l);

	free2dColMajor(D2); free2dColMajor(M2); free2dColMajor(M2Inverse);
}

void setRadialPropagator(complex double *U, complex double *D2, complex double *M2, int l) {
	complex double *V = alloc2dColMajor(gridR, gridR);
	complex double *Up = alloc2dColMajor(gridR, gridR); complex double *Um = alloc2dColMajor(gridR, gridR);

	copyColMajorMatrix(Up, D2, gridR); addRadialPotential(V, l);
	char TRANSA = 'N', TRANSB = 'N'; int GRID = gridR; complex double ALPHA = 1., BETA = 1.;
	printf("Just calling zgemm\n");
	zgemm_(&TRANSA, &TRANSB, &GRID, &GRID, &GRID, &ALPHA, M2, &GRID, V, &GRID, &BETA, Up, &GRID);

	for (int i = 0; i < gridR * gridR; i++) { Um[i] = M2[i] - I * Up[i] * dt; Up[i] = M2[i] + I * Up[i] * dt; }

	invertMatrix(Up, gridR);
	ALPHA = 1.; BETA = 0.;
	zgemm_(&TRANSA, &TRANSB, &GRID, &GRID, &GRID, &ALPHA, Up, &GRID, Um, &GRID, &BETA, U, &GRID);

	free(V); free(Up); free(Um);
}

void setRadialCoordinateVector(double *r) {
	for (int i = 0; i < gridR; i++) { r[i] = dr * (i + 1.); }
}

void setAngularCoeficientVector(double *c) {
	for (int l = 0; l < gridL; l++) { c[l] = sqrt((l + 1.) * (l + 1.) / ((2. * l + 1.) * (2. * l + 3.))); }
}

void setTridiagonalAtL (complex double *a, complex double *b, complex double *c,
						complex double *U, complex double *D2, complex double *M2,
						int l, double pm) {
	//( M 2 + i ( Δ 2 + M 2 V )τ ) ( M 2 – i ( Δ 2 + M 2 V )τ ).
	//Can be largely optimized with custum tridiagonal * diagonal algorithm
	complex double *V = alloc2dColMajor(gridR, gridR); //complex double *Upm = alloc2dColMajor(gridR, gridR);

	copyColMajorMatrix(U, D2, gridR); addRadialPotential(V, l);
	//char TRANSA = 'N', TRANSB = 'N'; int GRID = gridR; complex double ALPHA = 1., BETA = 1.;
	//zgemm_(&TRANSA, &TRANSB, &GRID, &GRID, &GRID, &ALPHA, M2, &GRID, V, &GRID, &BETA, U, &GRID);
	//this is faster but can be more optimal
	U[0 + gridR * (0)] += M2[0 + gridR * (0)] * V[0 + gridR * (0)];
	U[0 + gridR * (1)] += M2[0 + gridR * (1)] * V[1 + gridR * (1)];
	for (int i = 1; i < gridR - 1; i++) {
		U[i + gridR * (i - 1)] += M2[i + gridR * (i - 1)] * V[i - 1 + gridR * (i - 1)];
		U[i + gridR * (i)] += M2[i + gridR * (i)] * V[i + gridR * (i)];
		U[i + gridR * (i + 1)] += M2[i + gridR * (i + 1)] * V[i + 1 + gridR * (i + 1)];
	}
	U[gridR - 1 + gridR * (gridR - 2)] +=
			M2[gridR - 1 + gridR * (gridR - 2)] * V[gridR - 2 + gridR * (gridR - 2)];
	U[gridR - 1 + gridR * (gridR - 1)] +=
			M2[gridR - 1 + gridR * (gridR - 1)] * V[gridR - 1 + gridR * (gridR - 1)];


	/* This point we should take into account that U, M@, are tri-diagonal matrixes.
	 * This helps us to speed up the initialization.
	 */


	int i;
	#pragma omp parallel for default(shared) private(i) num_threads(2)
	for (i = 0; i < gridR * gridR; i++) { U[i] = M2[i] + I * pm * U[i] * dt; }

	a[0] = 0; b[0] = U[0 + gridR * (0)]; c[0] = U[0 + gridR * (1)];

	#pragma omp parallel for default(shared) private(i) num_threads(2)
	for (i = 1; i < gridR - 1; i++) {
		a[i] = U[i + gridR * (i - 1)]; b[i] = U[i + gridR * (i)]; c[i] = U[i + gridR * (i + 1)];
	}

	a[gridR - 1] = U[(gridR - 1) + gridR * (gridR - 2)];
	b[gridR - 1] = U[(gridR - 1) + gridR * (gridR - 1)];
	c[gridR - 1] = 0;

	free(V);
}

void tridiagonalMatrixToTridiagonalVectors (complex double *matrix,
											complex double *a, complex double * b, complex double *c,
											int grid) {
	a[0] = 0; b[0] = matrix[0 + grid * (0)]; c[0] = matrix[0 + grid * (1)];
	int i;
	#pragma omp parallel for default(shared) private(i) num_threads(2)
	for (i = 1; i < grid - 1; i++) {
		a[i] = matrix[i + grid * (i - 1)]; b[i] = matrix[i + grid * (i)]; c[i] = matrix[i + grid * (i + 1)];
	}

	a[grid - 1] = matrix[(grid - 1) + grid * (grid - 2)];
	b[grid - 1] = matrix[(grid - 1) + grid * (grid - 1)];
	c[grid - 1] = 0;
}



void setTridiagonalAtREt (complex double *a, complex double *b, complex double *c, int n, double pm, double Et) {
	a[0] = 0.; b[0] = 1.; c[0] = I * dt * pm * Et * r_[n] * c_[0];

	int l;
	#pragma omp parallel for default(shared) private(l) num_threads(2)
	for (l = 1; l < gridL - 1; l++) {
		a[l] = I * dt * pm * Et * r_[n] * c_[l - 1];
		b[l] = 1.;
		c[l] = I * dt * pm * Et * r_[n] * c_[l];
	}
	a[gridL - 1] = c[gridL - 2]; b[gridL - 1] = 1.;
}

complex double* alloc2dColMajor(int gridA, int gridB) {
	complex double *matrix = (complex double*)malloc(gridA * gridB * sizeof(complex double));
	return matrix;
}

complex double* alloc1dVector(int gridA) {
	complex double *vector = (complex double*)malloc(gridA * sizeof(complex double));
	return vector;
}

void free2dColMajor(complex double *matrix) {
	free(matrix);
}

void swapRowCol(complex double *PhiT, complex double *Phi, int row, int col) {
	int i, j;
	#pragma omp parallel for shared(PhiT, Phi) private(i,j) num_threads(2)
	for(i = 0; i < row; i++) {
		for (j = 0; j < col; j++) {
			PhiT[j + col * i] = Phi[i + row * j];
		}
	}
}

void copyMNMatrix(complex double *PhiC, complex double *Phi, int row, int col) {
	int i, j;
	#pragma omp parallel for shared(PhiC, Phi) private(i,j) num_threads(2)
	for(i = 0; i < row; i++) {
		for (j = 0; j < col; j++) {
			PhiC[i + row * j] = Phi[i + row * j];
		}
	}
}

void copyColMajorMatrix(complex double *copyA, complex double *A, int N) {
	int i;

	#pragma omp parallel for default(shared) private(i) num_threads(2)
	for (i = 0; i < N * N; i++)
		copyA[i] = A[i];
}

void zgeTranspose(complex double *AT, complex double *A, int grid) {
	for (int i = 0; i < grid; i++)
	  for(int j = 0; j < grid; j++)
		  AT[i + grid * j] = A[i * grid + j];
}
