/*
 * parameters.c
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */
#include "parameters.h"


double R;
double dr;
double dt;
double *r_;
double *c_;

double VImag;
int gridR;
int gridL;
int gridBound;
int LMax;
int LMaxBound;


int timesteps;			// no. time steps to print
int steps;				// time steps between printing

int initialK, initialL;

double E0, omega, tau, cep;

void setParameters() {
	R = 600.;
	LMax = 100;//50; //15
	LMaxBound = 30;//24;//12;//12;
	gridR = 6000;
	gridL = LMax + 1;
	gridBound = LMaxBound + 1;
	dr = R / gridR;
	dt = 0.01;


	timesteps=600;		// no. time steps to print
	steps=50;		// time steps between printing

	E0 = 0.03;
	omega = 0.056783;
	tau = 82.7;

	cep = 3.15;

	VImag = 0. * 100;

	initialK = 0; initialL = 1;
	//initialK = 1; initialL = 0;



	r_ = (double*)malloc(gridR * sizeof(double)); c_ = (double*)malloc(gridL * sizeof(double));
	setRadialCoordinateVector(r_); setAngularCoeficientVector(c_);


}


