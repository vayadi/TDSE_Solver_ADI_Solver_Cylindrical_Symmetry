/*
 * evolution.c
 *
 *  Created on: Oct 30, 2014
 *      Author: vayadi
 */

#include "evolution.h"

void evolutionStartLapack() {
	complex double *Phi = alloc2dColMajor(gridR, gridL); //work vector
	complex double *PhiTmp = alloc2dColMajor(gridR, gridL); //work vector
	complex double *H00 = alloc2dColMajor(gridR, gridR); //it faster to  store

	complex double **angularTridiagonalA = allocAngularTridiagonalVectors(),
					**angularTridiagonalB = allocAngularTridiagonalVectors(),
					**angularTridiagonalC = allocAngularTridiagonalVectors();
	complex double **radialTridiagonalAm = allocRadialTridiagonalVectors(),
					**radialTridiagonalBm = allocRadialTridiagonalVectors(),
					**radialTridiagonalCm = allocRadialTridiagonalVectors(),
					**radialTridiagonalAp = allocRadialTridiagonalVectors(),
					**radialTridiagonalBp = allocRadialTridiagonalVectors(),
					**radialTridiagonalCp = allocRadialTridiagonalVectors();
	complex double	**radialWorkTridiagonalAp = allocRadialTridiagonalVectors(),
					**radialWorkTridiagonalBp = allocRadialTridiagonalVectors(),
					**radialWorkTridiagonalCp = allocRadialTridiagonalVectors();

	int *numberOfBoundStates = allocNumberOfBoundStatesVector();

	char *baseFileName = "e";

	setNumberOfBoundStates(baseFileName, numberOfBoundStates);
	complex double ***boundStates = allocBoundStates(numberOfBoundStates);
	printf("Allocations done \n");
	loadAllBoundStatesFromFile(baseFileName, numberOfBoundStates, boundStates);
	printf("BoundStates loaded \n");

	double t = 0;

	printf("states loaded\n");
	/*
	for (int n = 0; n < gridR; n++)
		for (int l = 0; l < gridL; l++)
			Phi[n + gridR * l] = 0.;

	//superposition
	for (int n = 0; n < gridR; n++) {
		Phi[n + gridR * 0] =
				(1./sqrt(2.)) * (boundStates[0][1][n]);
		Phi[n + gridR * 1] =
				(1./sqrt(2.)) * (boundStates[1][0][n]);
	}


	printf("Initializing atomic Hamiltonian\n");
	setHAtom(H00, 0);
	printf("Atomic Hamiltonian initialized\n");

	printf("old\n");

	double n = NormSquare(Phi), en= E(Phi, H00) / n, z = Z(Phi) / n;

	printf("Norm = %f\t", n); printf("E = %f\t", en); printf("Z = %f\n", z);

	printf("new\n");

	n = NormSquare(Phi), en= Efast(Phi) / n, z = Z(Phi) / n;

	printf("Norm = %f\t", n); printf("E = %f\t", en); printf("Z = %f\n", z);


	exit(0);*/

	setRadialTridiagonalsAtL (radialTridiagonalAm, radialTridiagonalBm, radialTridiagonalCm,
							radialTridiagonalAp, radialTridiagonalBp, radialTridiagonalCp);

	printf("Initializing atomic Hamiltonian\n");
	//setHAtom(H00, 0);
	printf("Atomic Hamiltonian initialized\n");
	printf("Starting LOOP\n");

	for (int k = 0; k < 21; k++) {
		printf("K = %d \t L = %d \t CEP = %.2f\n", initialK, initialL, cep);
		//char name[255]; sprintf(name, "output-%d-%d-%.2f", initialK, initialL, cep);
		char name[255]; sprintf(name, "output-2s-%.2f", cep);
		t = 0;

		for (int n = 0; n < gridR; n++)
			for (int l = 0; l < gridL; l++)
				Phi[n + gridR * l] = 0.;

		//superposition
		for (int n = 0; n < gridR; n++) {
			Phi[n + gridR * 0] =
					1. * (1./sqrt(1.)) * (boundStates[0][1][n]);
			Phi[n + gridR * 1] =
					0. * (1./sqrt(1.)) * (boundStates[1][0][n]);
		}

		printf("Initializations done \n"); printf("Evolution\n");
		for (int i = 0; i <= timesteps; i++) {
			printf("i = %d\n", i);

			//if (i % 20 == 0)
				//probabilityDensityToFile(Phi,"probability",i);

			double n = NormSquare(Phi), en= Efast(Phi) / n, z = Z(Phi) / n;

			printf("Norm = %f\t", n); printf("E = %f\t", en); printf("Z = %f\n", z);

			statsToFile(name, i, t, E_z(t), n, en, z, Phi, boundStates, numberOfBoundStates);

			evolutionStepLapack(Phi, PhiTmp,
					angularTridiagonalA, angularTridiagonalB, angularTridiagonalC,
					radialTridiagonalAm, radialTridiagonalBm, radialTridiagonalCm,
					radialTridiagonalAp, radialTridiagonalBp, radialTridiagonalCp,
					radialWorkTridiagonalAp, radialWorkTridiagonalBp, radialWorkTridiagonalCp,
					t);

			t = t + 2. * steps * dt;
		}

		cep += 0.15;
	}

	free(Phi); free(PhiTmp);

	freeRadialTridiagonalVectors(radialTridiagonalAm);
	freeRadialTridiagonalVectors(radialTridiagonalBm);
	freeRadialTridiagonalVectors(radialTridiagonalCm);
	freeRadialTridiagonalVectors(radialTridiagonalAp);
	freeRadialTridiagonalVectors(radialTridiagonalBp);
	freeRadialTridiagonalVectors(radialTridiagonalCp);

	free(radialWorkTridiagonalAp);
	free(radialWorkTridiagonalBp);
	free(radialWorkTridiagonalCp);

	freeAngularTridiagonalVectors(angularTridiagonalA);
	freeAngularTridiagonalVectors(angularTridiagonalB);
	freeAngularTridiagonalVectors(angularTridiagonalC);
}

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
		double t) {

	swapRowCol(PhiTmp, Phi, gridR, gridL);

	for (int step = 0; step < steps; step++) {
		copyRadialTridiagonalVectors(radialWorkTridiagonalAp, radialTridiagonalAp);
		copyRadialTridiagonalVectors(radialWorkTridiagonalBp, radialTridiagonalBp);
		copyRadialTridiagonalVectors(radialWorkTridiagonalCp, radialTridiagonalCp);

		double Et = E_z(t);

		complex double *indexPhi = Phi, *indexPhiTmp = PhiTmp;

		for (int i = 0; i < gridR; i++) {
			setTridiagonalAtREt(angularTridiagonalA[i], angularTridiagonalB[i], angularTridiagonalC[i], i, -1., Et);
			char TRANS = 'N'; int N = gridL, NRHS = 1, LDX = gridL, LDB = gridL;
			double ALPHA = 1.0, BETA = 0;
			zlagtm_(&TRANS, &N, &NRHS, &ALPHA,
					angularTridiagonalA[i] + 1, angularTridiagonalB[i], angularTridiagonalC[i],
					indexPhiTmp, &LDX, &BETA, indexPhi, &LDB );
			indexPhi += gridL; indexPhiTmp += gridL;
		}
		copyMNMatrix(PhiTmp, Phi, gridR, gridL);
		swapRowCol(Phi, PhiTmp, gridL, gridR);

		indexPhi = Phi; indexPhiTmp = PhiTmp;

		for (int l = 0; l < gridL; l++) {
			char TRANS = 'N'; int N = gridR, NRHS = 1, LDX = gridR, LDB = gridR, INFO;
			double ALPHA = 1.0, BETA = 0.;
			zlagtm_(&TRANS, &N, &NRHS, &ALPHA,
					radialTridiagonalAm[l] + 1, radialTridiagonalBm[l], radialTridiagonalCm[l],
					indexPhi, &LDX, &BETA, indexPhiTmp, &LDB );
			zgtsv_(&N, &NRHS,
					radialWorkTridiagonalAp[l] + 1, radialWorkTridiagonalBp[l], radialWorkTridiagonalCp[l],
					indexPhiTmp, &LDB, &INFO);
			indexPhi += gridR; indexPhiTmp += gridR;
		}

		copyMNMatrix(Phi, PhiTmp, gridR, gridL);

		Et = E_z(t + dt);
		indexPhi = Phi; indexPhiTmp = PhiTmp;

		swapRowCol(PhiTmp, Phi, gridR, gridL);
		for (int i = 0; i < gridR; i++) {
			setTridiagonalAtREt(angularTridiagonalA[i], angularTridiagonalB[i], angularTridiagonalC[i], i, 1., Et);
			int N = gridL, NRHS = 1, LDB = gridL, INFO;
			zgtsv_(&N, &NRHS,
					angularTridiagonalA[i] + 1, angularTridiagonalB[i], angularTridiagonalC[i],
					indexPhiTmp, &LDB, &INFO);
			indexPhi += gridL; indexPhiTmp += gridL;
		}

		t += 2 * dt;
	}
	swapRowCol(Phi, PhiTmp, gridL, gridR);
}


void setRadialPropagators(complex double **radialPropagators) {
	complex double *D2 = alloc2dColMajor(gridR, gridR); complex double *M2 = alloc2dColMajor(gridR, gridR);
	setD2(D2); setM2(M2);
	for (int l = 0; l < gridL; l++) {
		printf("starting: l = %d\n", l );
		setRadialPropagator(radialPropagators[l], D2, M2, l);
		printf("finished l = %d\n", l );
	}
	free(D2); free(M2);
}

void setRadialTridiagonalsAtL (complex double **am, complex double **bm, complex double **cm,
						complex double **ap, complex double **bp, complex double **cp) {
	complex double *D2 = alloc2dColMajor(gridR, gridR); complex double *M2 = alloc2dColMajor(gridR, gridR);
	complex double *U = alloc2dColMajor(gridR, gridR);
	setD2(D2); setM2(M2);
	for (int l = 0; l < gridL; l++) {
		printf("starting: l = %d\n", l );
		setTridiagonalAtL(am[l], bm[l], cm[l], U, D2, M2, l, -1.0);
		setTridiagonalAtL(ap[l], bp[l], cp[l], U, D2, M2, l, 1.0);
		printf("finished l = %d\n", l );
	}
	free(D2); free(M2); free(U);
}

complex double** allocRadialPropagators() {
	complex double **radialPropagators = (complex double **)malloc(gridL * sizeof(complex double*));
	for (int l = 0; l < gridL; l++) {
		radialPropagators[l] = alloc2dColMajor(gridR, gridR);
	}
	return radialPropagators;
}


void freeRadialPropagators(complex double **radialPropagators) {
	for (int l = 0; l < gridL; l++) { free(radialPropagators[l]); }
	free(radialPropagators);
}

void copyRadialTridiagonalVectors(complex double **vectorsC, complex double **vectors) {
	for (int l = 0; l < gridL; l++) {
		for (int i = 0; i < gridR; i++) {
			vectorsC[l][i] = vectors[l][i];
		}
	}
}

complex double** allocAngularTridiagonalVectors() {
	complex double **angularTridiagonal = (complex double **)malloc(gridR * sizeof(complex double*));
	for(int i = 0; i < gridR; i++) { angularTridiagonal[i] = alloc1dVector(gridL); }
	return angularTridiagonal;
}

void freeAngularTridiagonalVectors(complex double **angularTridiagonal) {
	for(int i = 0; i < gridR; i++) { free(angularTridiagonal[i]); }
	free(angularTridiagonal);
}

complex double** allocRadialTridiagonalVectors() {
	complex double **angularTridiagonal = (complex double **)malloc(gridL * sizeof(complex double*));
	for(int i = 0; i < gridL; i++) { angularTridiagonal[i] = alloc1dVector(gridR); }
	return angularTridiagonal;
}

void freeRadialTridiagonalVectors(complex double **angularTridiagonal) {
	for(int i = 0; i < gridL; i++) { free(angularTridiagonal[i]); }
	free(angularTridiagonal);
}

int* allocNumberOfBoundStatesVector() {
	int *numberOfBoundStates = (int *)malloc(gridBound * sizeof(int));
	return numberOfBoundStates;
}

complex double*** allocBoundStates(int *numberOfBoundStates) {
	complex double ***boundStates = (complex double ***)malloc(gridBound * sizeof(complex double**));
	for(int l = 0; l < gridBound; l++) {
		boundStates[l] = (complex double **)malloc(numberOfBoundStates[l] * sizeof(complex double *));
		for (int n = 0; n < numberOfBoundStates[l]; n++) {
			boundStates[l][n] = alloc1dVector(gridR);
		}
	}
	return boundStates;
}

void freeBoundStates(complex double ***boundStates, int *numberOfBoundStates) {
	for(int l = 0; l < gridBound; l++) {
		for (int n = 0; n < numberOfBoundStates[l]; n++) {
			free(boundStates[l][n]);
		}
		free(boundStates[l]);
	}
	free(boundStates);
}




