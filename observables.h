/*
 * observables.h
 *
 *  Created on: Oct 28, 2014
 *      Author: vayadi
 */

#ifndef OBSERVABLES_H_
#define OBSERVABLES_H_


#include "parameters.h"
#include "potential.h"
#include "matrixes.h"


double NormSquare(complex double *Phi);
double E(complex double *Phi, complex double *H00);
double Z(complex double *Phi);
double Efast(complex double *Phi);


#endif /* OBSERVABLES_H_ */
