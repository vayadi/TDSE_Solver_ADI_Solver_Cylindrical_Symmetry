/*
 * parameters.h
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */

#ifndef PARAMETERS_H_
#define PARAMETERS_H_

#include <stdlib.h>
#include <omp.h>
#include "matrixes.h"

#define M_PI 3.14159265358979323846

extern double R;
extern double dr;
extern double dt;
extern double *r_;
extern double *c_;

extern double VImag;
extern int gridR;
extern int gridL;
extern int gridBound;
extern int LMax;
extern int LMaxBound;


extern int timesteps;			// no. time steps to print
extern int steps;				// time steps between printing

extern double E0, omega, tau, cep;

extern int initialK, initialL;



void setParameters();

#endif /* PARAMETERS_H_ */
