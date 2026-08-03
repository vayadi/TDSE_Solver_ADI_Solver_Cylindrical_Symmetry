/*
 * io.h
 *
 *  Created on: Oct 30, 2014
 *      Author: vayadi
 */

#ifndef IO_H_
#define IO_H_

#include <stdlib.h>
#include <stdio.h>
#include <complex.h>
#include <termios.h>
#include <unistd.h>

#include "matrixes.h"
#include "parameters.h"
#include "wavefunction.h"

void probabilityDensityToFile (complex double *Phi, char *baseFileName,int nth);

void eigenSystemToFile (char *baseFName, int l, complex double *vec, complex double *val);

void statsToFile (char* baseFileName, int l, double t, double E, double norm, double H0, double z,
					complex double *Phi, complex double ***boundStates, int *numberOfBoundStates);

void loadLowestEigenToLFromFile (char *baseFName, int l, complex double *vec);

void setNumberOfBoundStates(char *baseFName, int *numberOfBoundStates);

void loadAllBoundStatesFromFile (char *baseFName, int *numberOfBoundStates, complex double ***boundStates);

void loadBoundStatesFromFile (char *baseFName, int l, int cols, complex double **vectors);

int countEigenVectorsInFile (char *baseFName, int l);

#endif /* IO_H_ */
