#include "WENO_Euler.h"
#include <iostream>
#include <vector>
#include <fstream>
#include <cmath>

int main(){
    int value;
    int nx;
    cout << "Enter number of grid points: ";
    cin >> nx;

    cout << "1:Sod Problem, 2:Lax Problem" << endl;
    cin >> value;

    double gamma = 1.4;
    double x_min = 0.0, x_max = 1.0;
    double dx = (x_max-x_min)/(nx-1);
    double CFL = (value == 1) ? 0.4 : 0.6;
    int ng = 3;

    vector <double> x(nx);
    for(int i = 0; i<nx; ++i) x[i] = x_min + i*dx;

    double rho_L, u_L, p_L, rho_R, u_R, p_R, x0 = 0.5;
    double t_end;
    string left_bc, right_bc;

    if(value == 1) {
        rho_L=1.0, u_L=0.0, p_L=1.0;
        rho_R= 0.125, u_R=0.0, p_R=0.1;
        left_bc = "Neumann";
        right_bc = "Neumann";
    } else if (value == 2) {
        rho_L=0.445, u_L=0.698, p_L = 3.528;
        rho_R= 0.5, u_R=0.0, p_R=0.57;
        left_bc = "Neumann";
        right_bc = "Neumann";
    } else {
        cerr << "Invalid input\n";
        return -1;
    }

    EulerSolver solver(gamma);
    vector <vector<double> > U(3, vector<double>(nx+2*ng,0.0));

    for(int i = 0;i < nx; ++i){
        double rho = (x[i] < x0) ? rho_L: rho_R;
        double u = (x[i] < x0) ? u_L: u_R;
        double p = (x[i]<x0) ? p_L: p_R;
        auto cons = solver.primitive_to_conservative(rho, u ,p);
        for(int j = 0;j < 3;++j){
            U[j][i+ng] = cons[j];
        }
    }

    double t = 0.0;
    t_end = (value == 1)?0.2:0.16;

    while(t < t_end){
        vector<double> rho(U[0].size()), u(U[0].size()), p(U[0].size());
        for(size_t i = 0; i <U[0].size(); ++i){
            vector <double> tmp(3);
            tmp[0] = U[0][i];
            tmp[1] = U[1][i];
            tmp[2] = U[2][i];
            solver.conservative_to_primitive(tmp, rho[i], u[i], p[i]);
        };

        double dt_min = 1e9;
        for(size_t i = ng; i < U[0].size()-ng; ++i){
            double c = sqrt(gamma * max(p[i], 1e-12) / max(rho[i], 1e-12));
            double denom = fabs(u[i]) + c;
            if (!isfinite(denom) || denom < 1e-8)
                denom = 1e-8;
            double local = CFL * dx / denom;
            dt_min = min(dt_min, local);
        };

        double dt = dt_min;
        if (t + dt > t_end)
                dt = t_end - t;
        cout << "t = " << t << ":" << "dt = " << dt << endl;
        U = solver.rk3_step(U, dt, dx, ng, left_bc, right_bc);
        t += dt;

    }

    string output_dir = "/Users/hondashoki/Desktop/BVD/code/Result/Euler/C++";
    string filename = (value == 1) ? "Sod_result.csv" : "Lax_result.csv";
    ofstream fout(output_dir + "/" + filename);

    fout << "x,rho,u,p\n";
    for (int i = ng; i < nx+ng; ++i) {
        double rho,u,p;
        vector <double> tmp(3);
        tmp[0] = U[0][i];
        tmp[1] = U[1][i];
        tmp[2] = U[2][i];
        solver.conservative_to_primitive(tmp, rho,u,p);
        fout << x[i-ng] << "," << rho << "," << u << "," << p << "\n";
    }
    fout.close();

    cout << "Complete\n";
    return 0;
}