#define _USE_MATH_DEFINES
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <iostream>

#define i_max 100
#define XL -1.0
#define XR 1.0
#define a 1.0
#define tstop 2.0
#define gc 3
using namespace std;
FILE *fp;

int i;
double x[i_max+1];
double u[i_max];     
double ue[i_max];    
double Lh_u[i_max];
double u_star[i_max];
double u_b[i_max];
double ul[i_max+1];  
double ur[i_max+1];    
double f[i_max+1];   
//double f_high[i_max + 1], f_low[i_max + 1]; 
double dx;            
double dt;           
int n;          
double t;     


double sign(double);
void graph(); 
void graph1(); 
void initc(int);

double weno_func();
void reconstruction_weno();
void riemann_roe();
void update();
void RK_1st();
void RK_2nd();
void bc();
void exact(int);

int main(){
	int sw1;
	fp = popen("gnuplot -persistent", "w");
	cin >> sw1;

	n = 0;  
	t = 0.0;
	initc(sw1);	
	exact(sw1);

	//fprintf(fp, "set terminal gif animate \n"); // animatation mode
	//fprintf(fp, "set output 'p4-weno.gif'\n");

	graph();
	getchar();

	while (t <= tstop)
	{
		n = n + 1;
		t = t + dt;
		reconstruction_weno();
		riemann_roe();
		//update();
		RK_1st();
		bc();
		reconstruction_weno();
		riemann_roe();
		RK_2nd();
		bc();
		exact(sw1);
		graph();
		//printf("n=%d, t=%f, \n", n, t);
	}
    graph1();	
	printf("Press Enter key to finish.\n");
    getchar();
}


void initc(int sw1) { 
	dx = (XR - XL) / ((double)i_max - (double)gc*2.0);
	dt = 0.2 * dx;
	printf("CFL=%f\n", a*dt/dx);
	x[0] = XL - (double)gc * dx;
	for (i = 1; i <= i_max; i++) {
		x[i] = x[i - 1] + dx;
	}

	for (i = 0; i <= i_max; i++) {
		ul[i] = 0.0;  
		ur[i] = 0.0;
		f[i] = 0.0;
	}

	for (i = 0; i <= i_max - 1; i++) {
		u[i] = 0.0;
	}

	switch (sw1)
	{
	case 1:
		for (i = 0; i <= i_max - 1; i++) {
			u[i] = 0.5 * (1.1 + sin(2. * M_PI * (x[i] - x[gc])));
		}
		break;
	case 2:	
		for (i = 0; i <= i_max - 1; i++) {
			u[i] = 0.1;
		}
		for (i = i_max / 2 - 10; i <= i_max / 2 + 10; i++) {
			u[i] = 1.0;
		}
		break;
	default:
		printf("a");
		break;
	}
}

double weno_func(double qm2, double qm1, double q00, double qp1, double qp2) {
	double u0, u1, u2, w0, w1, w2, alp0, alp1, alp2, beta0, beta1, beta2, tmp;
	u0 = (2.0*qm2 - 7.0*qm1 + 11.0*q00)/6.0;
	u1 = (-qm1 + 5.0*q00 + 2.0*qp1)/6.0;
	u2 = (2.0*q00 + 5.0*qp1 - qp2)/6.0;

	tmp = qm2 - 2.0*qm1 + q00;
	beta0 = 13.0/12.0*tmp*tmp;
	tmp = qm2 - 4.0*qm1 + 3.0*q00;
	beta0 = beta0+tmp*tmp/4.0;

	tmp = qm1 - 2.0*q00 + qp1;
	beta1 = 13.0/12.0*tmp*tmp;
	tmp = qm1 - qp1;
	beta1 = beta1+tmp*tmp/4.0;

	tmp = q00 - 2.0*qp1 + qp2;
	beta2 = 13.0/12.0*tmp*tmp;
	tmp = 3.0*q00 - 4.0*qp1 + qp2;
	beta2 = beta2+tmp*tmp/4.0;

	alp0 = 0.1*(beta0 + fabs(beta0 - beta2) + 1.0e-20)/(beta0 + 1.0e-20);
	alp1 = 0.6*(beta1 + fabs(beta0 - beta2) + 1.0e-20)/(beta1 + 1.0e-20);
	alp2 = 0.3*(beta2 + fabs(beta0 - beta2) + 1.0e-20)/(beta2 + 1.0e-20);

	w0 = alp0/(alp0+alp1+alp2);
	w1 = alp1/(alp0+alp1+alp2);
	w2 = alp2/(alp0+alp1+alp2);

	return w0*u0 + w1*u1 + w2*u2;
}

void reconstruction_weno() {
	double deltaL, deltaR;
	for (i = 2; i <= i_max-3; i++) {
		/*
		if (i == 0) {
			ul[i] = weno_func(u[i_max-5], u[i_max-4], u[i], u[i+1], u[i+2]);
			ur[i] = weno_func(u[i+3], u[i+2], u[i+1], u[i], u[i_max-4]);
		}
		else if (i == 1) {
			ul[i] = weno_func(u[i_max-4], u[i-1], u[i], u[i+1], u[i+2]);
			ur[i] = weno_func(u[i+3], u[i+2], u[i+1], u[i], u[i-1]);
		}
		else if (i == i_max-1) {
			ul[i] = weno_func(u[i-2], u[i-1], u[i], u[4], u[5]);
			ur[i] = weno_func(u[6], u[5], u[4], u[i], u[i-1]);
		}
		else if (i == i_max-2) {
			ul[i] = weno_func(u[i-2], u[i-1], u[i], u[i+1], u[4]);
			ur[i] = weno_func(u[5], u[4], u[i-1], u[i], u[i-1]);
		}
		else if (i == i_max-3) {
			ul[i] = weno_func(u[i-2], u[i-1], u[i], u[i+1], u[i+2]);
			ur[i] = weno_func(u[4], u[i-2], u[i-1], u[i], u[i-1]);
		}
		else {
			ul[i] = weno_func(u[i-2], u[i-1], u[i], u[i+1], u[i+2]);
			ur[i] = weno_func(u[i+3], u[i+2], u[i+1], u[i], u[i-1]);
		}
		*/
		ul[i] = weno_func(u[i-2], u[i-1], u[i], u[i+1], u[i+2]);
		ur[i] = weno_func(u[i+3], u[i+2], u[i+1], u[i], u[i-1]);
		//deltaL = ul[i] - u[i-1];
		//deltaR = u[i] - ur[i];
		//ul[i] = ul[i] - a * dt/dx * deltaL;
		//ur[i] = ur[i] - a * dt/dx * deltaR;
	}
}
	

void riemann_roe() {
	for (i = 2; i <= i_max - 3; i++) {
		f[i] = 1.0 / 2.0*(a*ul[i] + a * ur[i]) - 1.0 / 2.0*fabs(a)*(ur[i] - ul[i]);
	}
}


void update() {
	for (i = 2; i <= i_max - 4; i++) {
		u[i] = u[i] - dt / dx * (f[i + 1] - f[i]);
	}
}

void exact(int sw1) {
	double xc, xl, xr;
	switch (sw1)
	{
	case 1:
		for (i = 0; i <= i_max - 1; i++) {
			ue[i] = 0.5 * (1.1 + sin(2. * M_PI * ((x[i] - x[gc]) - a * t)));
		}
		break;

	case 2:
		xc = a * t - XL;
		xc = fmod(xc, XR-XL);
		xc = xc + XL;
		xl = xc - dx * 10.;
		if (xl < XL - dx * 0.0)
		{
			xl = XR-XL + xl + dx * 0.0;
		}
		xr = xc + dx * 10.;
		if (xr > XR - dx * 0.0)
		{
			xr = XL-XR + xr + dx * 0.0;
		}
		if (xl <= xr)
		{
			for (i = 0; i <= i_max - 1; i++) {
				ue[i] = 0.1;
				if (dx * double(i - i_max / 2) + (XL+XR)/2 >= xl && dx * double(i - i_max / 2) + (XL+XR)/2<= xr)
				{
					ue[i] = 1.0;
				}
			}
		}
		if (xl >= xr)
		{
			for (i = 0; i <= i_max - 1; i++) {
				ue[i] = 1.0;
				if (dx * double(i - i_max / 2) + (XL+XR)/2 >= xr && dx * double(i - i_max / 2) + (XL+XR)/2 <= xl)
				{
					ue[i] = 0.1;
				}
			}
		}
		break;
	}
}

void RK_1st(){
	for (i = 3; i <= i_max - 3; i++) {
		Lh_u[i]  = (f[i-1] - f[i])/ dx;
		u_star[i]  = u[i]  + dt * Lh_u[i];
		u_b[i]  = u[i];
		u[i]    = u_star[i];
	}
}

void RK_2nd(){
	for (i = 3; i <= i_max - 3; i++) {
		u[i]  = u_b[i]  + 0.5 * (Lh_u[i]  + (f[i-1] - f[i]) / dx) * dt;
	}
}

void bc() {  
	u[0] = u[i_max - 6];  
	u[1] = u[i_max - 5]; 
	u[2] = u[i_max - 4];
	u[i_max - 3] = u[3];
	u[i_max - 2] = u[4]; 
	u[i_max - 1] = u[5];
}


double sign(double x) {
	if (x >= 0) return 1;
	else return -1;
}


void graph() 
{

	fprintf(fp, "set xrange [-1:1] \n"); 
	fprintf(fp, "set yrange [-0.25:1.25] \n");

	fprintf(fp, "set xtics -1,0.5,1  \n");
	fprintf(fp, "set ytics 0,0.5,1  \n");

	fprintf(fp, "plot 0 title 'X-axis'lw 3.5 lc rgb 'black',");
	fprintf(fp, " '-'title 'Exact sol.' w line lw 2.5  lc rgb 'red',");
	fprintf(fp, " '-'title 'Numerical sol.' w point pt 7 ps 1 lc rgb 'blue'\n");
	for (i = 1; i <= i_max - 1; i++) {
		fprintf(fp, "%f %f \n", x[i], ue[i]);
	}
	fprintf(fp, "e \n");
	for (i = 1; i <= i_max - 1; i++) {
		fprintf(fp, "%f %f \n", x[i], u[i]);
	}
	fprintf(fp, "e \n");
	fflush(fp);
}

void graph1(){
	fprintf(fp, "set terminal png \n");
	fprintf(fp, "set output 'p4-weno.png' \n");
	fprintf(fp, "set xrange [-1:1] \n"); 
	fprintf(fp, "set yrange [-0.25:1.25] \n"); 
	fprintf(fp, "set xtics -1,0.5,1  \n"); 
	fprintf(fp, "set ytics 0,0.5,1  \n"); 
	fprintf(fp, "plot 0 title 'X-axis'lw 3.5 lc rgb 'black',"); 
	fprintf(fp, " '-'title 'Exact sol.' w line lw 2.5  lc rgb 'red',");
	fprintf(fp, " '-'title 'Numerical sol.' w point pt 7 ps 1 lc rgb 'blue'\n");
	for (i = 1; i <= i_max - 1; i++) {
		fprintf(fp, "%f %f \n", x[i], ue[i]);
	}
	fprintf(fp, "e \n");
	for (i = 1; i <= i_max - 1; i++) {
		fprintf(fp, "%f %f \n", x[i], u[i]);
	}
	fprintf(fp, "e \n");
	fflush(fp);
}
