/*
 * io.c
 *
 *  Created on: Oct 30, 2014
 *      Author: vayadi
 */

#include "io.h"

void statsToFile (char* baseFileName, int l, double t, double E, double norm, double H0, double z, complex double *Phi, complex double ***boundStates, int *numberOfBoundStates) {
	char buf[255]; sprintf(buf, "%s.dat", baseFileName);
	FILE *output = fopen(buf, "a"); double sum = 0;

    fprintf(output, "%.17g %.17g %.17g %.17g %.17g " , t, E, norm, H0, z);

    for (int l = 0; l < gridBound; l++) {
    	complex double *PhiIndex = Phi + gridR * l;
    	for (int n = 0; n < numberOfBoundStates[l]; n++) {
    		int N = gridR, INCX = 1, INCY = 1;
    		complex double prod = zdotc_(&N, PhiIndex, &INCX, boundStates[l][n], &INCY);
    		fprintf(output, "%.17g ", cabs(prod) * cabs(prod));
    		sum += cabs(prod) * cabs(prod);
    	}
    }

    fprintf(output, "%.17g \n", sum);

    fclose(output);
}

void probabilityDensityToFile (complex double *Phi, char *baseFileName,int nth) {
	FILE *output; char buf[255];

	sprintf(buf, "%s-%d.dat", baseFileName, nth);
	output = fopen(buf,"w");
	if (output == NULL) {
		printf("Probability FILE CAN NOT BE CREATED\n");
		exit(1);
	}
	else {
		complex double *Psi = alloc2dColMajor(gridR, 2 * gridR - 1);

		printf("Transforming <Phi> to cylindrical coordinates\n");
		sphericalToCylindrical(Phi, Psi);
		printf("Done\n");

		for (int i = 1; i < gridR; i++) {
			double rho = i *dr;
			for (int j = 0; j < 2 * gridR - 1; j++) {
				double z = (j - gridR + 1) * dr;
				fprintf(output, "%lf %lf %lf %lf\n", rho, z, cabs(Psi[i + gridR *j]) * cabs(Psi[i + gridR * j]), rho * cabs(Psi[i + gridR *j]) * cabs(Psi[i + gridR * j]));
			}
			fprintf(output, "\n");
		}
		free2dColMajor(Psi);
	}
	fclose(output);
}

void loadLowestEigenToLFromFile (char *baseFName, int l, complex double *vec) {
	char buf[255]; sprintf(buf, "%s-%d-vec-%d.dat", baseFName, l, gridR);
	FILE *input = fopen(buf, "r");


	int cols=0;
	if (input == NULL) { printf("Eigenvector FILE CAN NOT READ\n"); }
	else {

		double tmp1 = 0, tmp2 = 0;

		while (fscanf(input, "%lg %lg", &tmp1, &tmp2) == 2) {
			cols++;
		}
	}
	cols /= gridR;
	printf("cols = %d\n", cols);
    fclose(input);

    input = fopen(buf, "r");
	if (input == NULL) { printf("Eigenvector FILE CAN NOT READ\n"); }
	else {
		double tmp1 = 0, tmp2 = 0;
        for(int i = 0; i < gridR; i++) {
            for (int j = 0; j < cols; j++) {
            	fscanf(input, "%lg %lg", &tmp1, &tmp2);
            	if (j == 0) {
            		vec[i + gridR * l] = tmp1 + I * tmp2;
            	}
            }
            fprintf(input, "\n");
        }
    }
    fclose(input);
}


void setNumberOfBoundStates(char *baseFName, int *numberOfBoundStates) {
	for (int l = 0; l < gridBound; l++) {
		numberOfBoundStates[l] = countEigenVectorsInFile(baseFName, l);
	}
}

void loadAllBoundStatesFromFile (char *baseFName, int *numberOfBoundStates, complex double ***boundStates) {
	for (int l = 0; l < gridBound; l++) {
		printf("%d\n", l);
		loadBoundStatesFromFile(baseFName, l,  numberOfBoundStates[l], boundStates[l]);
	}
}

void loadBoundStatesFromFile (char *baseFName, int l, int cols, complex double **vectors) {
	char buf[255]; sprintf(buf, "%s-%d-vec-%d.dat", baseFName, l, gridR);
	FILE *input = fopen(buf, "r");

	if (input == NULL) { printf("Eigenvector FILE CAN NOT READ\n"); exit(1);}
	else {
		double tmp1 = 0, tmp2 = 0;
        for(int i = 0; i < gridR; i++) {
            for (int j = 0; j < cols; j++) {
            	fscanf(input, "%lg %lg", &tmp1, &tmp2);
            	vectors[j][i] = tmp1 + I * tmp2;
            }
            fprintf(input, "\n");
        }
    }
    fclose(input);
}


int countEigenVectorsInFile (char *baseFName, int l) {
	char buf[255]; sprintf(buf, "%s-%d-vec-%d.dat", baseFName, l, gridR);
	FILE *input = fopen(buf, "r");


	int cols=0;
	if (input == NULL) { printf("Eigenvector FILE CAN NOT READ\n"); }
	else {

		double tmp1 = 0, tmp2 = 0;

		while (fscanf(input, "%lg %lg", &tmp1, &tmp2) == 2) {
			cols++;
		}
	}
	cols /= gridR;
    fclose(input);
    return cols;
}



void eigenSystemToFile (char *baseFName, int l, complex double *vec, complex double *val) {
	char buf[255]; sprintf(buf, "%s-%d-vec-%d.dat", baseFName, l, gridR);
	FILE *output = fopen(buf, "w");

	if (output == NULL) { printf("Eigenvector FILE CAN NOT CREATED\n"); }
	else {
        for(int i = 0; i < gridR; i++) {
            for (int j = 0; j < gridR; j++) {
            	if (creal(val[j]) < 0.)
            		fprintf(output, "%.17g %.17g\t",creal(vec[i + gridR * j]), cimag(vec[i + gridR * j]));
            }
            fprintf(output, "\n");
        }
    }
    fclose(output);

    sprintf(buf, "%s-%d-val-%d.dat", baseFName, l, gridR);
	output = fopen(buf, "w");

	if (output == NULL) {
        printf("Eigenvalues FILE CAN NOT CREATED\n");// Error, file not found
    } else {
        for(int i = 0; i < gridR; i++) {
        	if (creal(val[i]) < 0.)
        		fprintf(output, "%.17g %.17g\n", creal(val[i]), cimag(val[i]));
        }
    }

    fclose(output);
}

