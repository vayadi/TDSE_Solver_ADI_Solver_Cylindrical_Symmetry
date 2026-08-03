/*
 * evolution.h
 *
 *  Created on: Nov 3, 2014
 *      Author: vayadi
 */

#ifndef EVOLUTION_H_
#define EVOLUTION_H_

#include <omp.h>
#include "observables.h"
#include "potential.h"
#include "matrixes.h"
#include "io.h"
#include "parameters.h"


complex double** allocRadialPropagators();
void freeRadialPropagators(complex double **radialPropagators);
void setRadialPropagators(complex double **radialPropagators);
void setRadialTridiagonalsAtL (complex double **am, complex double **bm, complex double **cm,
						complex double **ap, complex double **bp, complex double **cp);

complex double** allocAngularTridiagonalVectors();
complex double** allocRadialTridiagonalVectors();

void copyRadialTridiagonalVectors(complex double **vectorsC, complex double **vectors);

void freeAngularTridiagonalVectors(complex double **angularTridiagonal);
void freeRadialTridiagonalVectors(complex double **angularTridiagonal);

int* allocNumberOfBoundStatesVector();
complex double*** allocBoundStates(int *numberOfBoundStates);
void freeBoundStates(complex double ***boundStates, int *numberOfBoundStates);

void evolutionStartLapack();
void evolutionStepLapack(complex double *Phi, complex double *PhiTmp,
		complex double **angularTridiagonalA,
		complex double **angularTridiagonalB,
		complex double **angularTridiagonalC,
		complex double **radialTridiagonalAm,
		complex double **radialTridiagonalBm,
		complex double **radialTridiagonalCm,
		complex double **radialTridiagonalAp,
		complex double **radialTridiagonalBp,
		complex double **radialTridiagonalCp,
		complex double **radialWorkTridiagonalAp,
		complex double **radialWorkTridiagonalBp,
		complex double **radialWorkTridiagonalCp,
		double t);


#endif /* EVOLUTION_H_ */
