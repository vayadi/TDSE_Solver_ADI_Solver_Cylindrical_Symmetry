/*
 * eigens.c
 *
 *  Created on: Oct 21, 2014
 *      Author: vayadi
 */
#include "eigens.h"

void eigenSystem(complex double * HAtom, int l) {
	int INFO, GRID = gridR, LDA = GRID, LDVL = 1, LDVR = GRID, LWORK = 4 * GRID;
	char JOBVL = 'N', JOBVR = 'V';

	complex double *VECTORS = alloc2dColMajor(GRID, GRID);
	complex double *VALUES = alloc2dColMajor(GRID, 1);
	complex double *WORK =  alloc2dColMajor(LWORK, 1);
	complex double *RWORK = alloc2dColMajor(2 * GRID, 1);

	complex double VL[1];

	zgeev_( &JOBVL, &JOBVR, &GRID, HAtom, &LDA, VALUES, VL, &LDVL,
				VECTORS, &LDVR, WORK, &LWORK, RWORK, &INFO);

	eigen_sort (VALUES, VECTORS);

	printf("l = %d\n", l);
	for (int i = 0; i < GRID; i++)
		if (creal(VALUES[i]) < 0.)
			printf("%f + %f I\n", creal(VALUES[i]), cimag(VALUES[i]));

	eigenSystemToFile ("e", l, VECTORS, VALUES);

	free2dColMajor(VECTORS); free2dColMajor(VALUES); free2dColMajor(WORK); free2dColMajor(RWORK);

}

int compare_n_d (const void * a, const void * b) {
    double aerr = creal(((numbered_complex*)a)->value);
    double berr = creal(((numbered_complex*)b)->value);

    return aerr < berr ? -1 : aerr > berr ? 1 : 0;
}

void eigen_sort (double complex *val, double complex *vec) {
	int grid = gridR;
	numbered_complex *eval_number_pairs = (numbered_complex *) malloc (grid * sizeof(numbered_complex));
	double complex *evec = (double complex *) malloc (grid * grid * sizeof(double complex));

	copyColMajorMatrix(evec, vec, grid);

	for (int i = 0; i < grid; i++) {
		eval_number_pairs[i].value = val[i]; eval_number_pairs[i].number = i;
	}

	qsort(eval_number_pairs, grid, sizeof(numbered_complex), compare_n_d );

	for (int j = 0; j < grid; j++) {
		val[j] = eval_number_pairs[j].value;
		int k = eval_number_pairs[j].number;
		for (int i = 0; i < grid; i++) {
			vec[i + grid * j] = evec[i + grid * k];
		}
	}

	free(eval_number_pairs); free(evec);
}
