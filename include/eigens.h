/*
 * eigens.h
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */

#ifndef EIGENS_H_
#define EIGENS_H_

#include <stdlib.h>
#include <complex.h>
#include "parameters.h"
#include "matrixes.h"
#include "io.h"

typedef struct numbered_complex
{
   complex value;
   int number;
} numbered_complex;

extern void zgeev_(char *JOBVL, char *JOBVR, int *GRID,
				complex double *HAtom, int *LDA, complex double *VALUES, complex double *VL, int *LDVL,
				complex double *VECTORS, int *LDVR, complex double *WORK, int *LWORK, complex double *RWORK, int *INFO);

void eigenSystem(complex double * HAtom, int l);

void eigen_sort (double complex *val, double complex *vec);


#endif /* EIGENS_H_ */
