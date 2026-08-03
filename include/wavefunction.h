/*
 * wavefunction.h
 *
 *  Created on: Nov 15, 2014
 *      Author: vayadi
 */

#ifndef WAVEFUNCTION_H_
#define WAVEFUNCTION_H_

#include <complex.h>
#include <math.h>
#include "parameters.h"


void sphericalToCylindrical(complex double *Phi, complex double *Psi);
void nrerror(char *error_text);

double plgndr(int l, int m, double x);
double Y_l0(int l, double cosTheta);


#endif /* WAVEFUNCTION_H_ */
