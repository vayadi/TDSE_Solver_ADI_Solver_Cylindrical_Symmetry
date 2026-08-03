/*
 * potential.c
 *
 *  Created on: Oct 28, 2014
 *      Author: vayadi
 */

#include "potential.h"

double E_z(double t) {
	//return E0 * sin(omega * t);
	//return E0 * exp(-(t * t)/(2.*tau*tau)) * cos(omega * t);

	/*
	 * plot sin(3.14 * x / 600)*sin(3.14* x / 600) * sin(0.056 * x)
	 * plot exp(-(x - 300)*(x-300)/(82.7*82.7)) * sin(0.056 * x), sin(3.14 * x / 600)*sin(3.14* x / 600) * sin(0.056 * x)
	 *
	 */

	//plot (sin(3.14 * x / 500) * sin(3.14 * x / 500)) * sin(0.057 * x), exp(-(x-250)*(x-250) / (2*82.7*82.7))*sin(0.057*(x))


	if (t > 500 || t < 0)
		return 0;
	else
		return E0 * (sin(M_PI * t / 500.)) * (sin(M_PI * t / 500.)) * cos(omega * t + cep);

}






