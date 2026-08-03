/*
 * matrixes.h
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */

#ifndef MATRIXES_H_
#define MATRIXES_H_
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <omp.h>
#include "parameters.h"

extern void zgetrf_(int *M, int *N,
					complex double *A, int *LDA, int *IPIV, int *INFO);
extern void zgetri_(int *N, complex double *A, int *LDA, int *IPIV,
					complex double *WORK, int *LWORK, int *INFO);
extern void zgemv_(char *TRANS, int *M, int *N,
					complex double *ALPHA, complex double *A, int *LDA,
					complex double *X, int *INCX, complex double *BETA, complex double *Y, int *INCY);
extern void zgemm_(char *TRANSA, char *TRANSB, int *M, int *N, int *K,
					complex double *ALPHA, complex double *A, int *LDA,
					complex double *B, int *LDB, complex double *BETA,
					complex double *C, int *LDC );

extern void zgtsv_(int *N, int *NRHS,
					complex double *DL, complex double *D, complex double *DU,
					complex double *B,
					int *LDB, int *INFO);

extern void zlagtm_(char* TRANS, int *N, int *NRHS, double *ALPHA,
					complex double *DL, complex double *D, complex double *DU,
					complex double *X,
					int *LDX, double *BETA, complex double *B, int *LDB );

extern complex double zdotc_(int *N, complex double *ZX, int *INCX, complex double *ZY, int *INCY);

void setD2(complex double *D2);
void setM2(complex double *M2);
void addRadialPotential(complex double *H, int l);
void setHAtom(complex double *HAtom, int l);
void setHAtomSecondOrder(complex double *HAtom, int l);

void setTridiagonalAtREt (complex double *a, complex double *b, complex double *c, int n, double pm, double Et);
void setTridiagonalAtL (complex double *a, complex double *b, complex double *c,
						complex double *U, complex double *D2, complex double *M2,
						int l, double pm);
void tridiagonalMatrixToTridiagonalVectors (complex double *matrix,
											complex double *a, complex double * b, complex double *c,
											int grid);
void setRadialPropagator(complex double *U, complex double *D2, complex double *M2, int l);
void setRadialCoordinateVector(double *r);
void setAngularCoeficientVector(double *c);

complex double* alloc2dColMajor(int gridA, int gridB);
complex double* alloc1dVector(int gridA);
void free2dColMajor(complex double *matrix);
void copyColMajorMatrix(complex double *copyA, complex double *A, int N);
void swapRowCol(complex double *PhiT, complex double *Phi, int row, int col);
void copyMNMatrix(complex double *PhiC, complex double *Phi, int row, int col);
void zgeTranspose(complex double *AT, complex double *A, int grid);
void printColMajorMatrixTopLeftBlock(complex double *A, int N, int m);

#endif /* MATRIXES_H_ */
