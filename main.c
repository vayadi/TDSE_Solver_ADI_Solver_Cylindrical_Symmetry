/*
 ============================================================================
 Name        : tests.c
 Author      : 
 Version     :
 Copyright   : Your copyright notice
 Description : Hello World in C, Ansi-style
 ============================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <complex.h>

#include "parameters.h"
#include "matrixes.h"
#include "eigens.h"
#include "evolution.h"

int main(void) {
	setParameters();
	printf("gridR = %d, gridL = %d\n", gridR, gridL);

/*
	complex double *H = alloc2dColMajor(gridR, gridR);
	printf("allocation done \n");

	for (int l = 0; l < 40; l++) {
		setHAtom(H, l);//setHAtomSecondOrder(H, 0);
		printf("H set\n");

		eigenSystem(H, l);
	}
	free(H);
*/
	evolutionStartLapack();
}


