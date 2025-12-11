#ifndef WENO_Euler_H
#define WENO_Euler_H

#include <vector>
#include <cmath>
#include <iostream>
using namespace std;

class BaseSolver {
protected:
    double gamma;
public:
    BaseSolver(double gamma);
    virtual vector< vector<double> > compute_rhs(
        const vector<vector<double> >& U_bar, double dx) = 0;

    vector< vector<double> > rk3_step(
        const vector< vector<double> >& U_bar, double dt, double dx, int ng,string left_bc, string right_bc);
};


class WENO5 {
protected:
    double g1, g2, g3, eps;
public:
    WENO5();
    double left_calculation(const vector<double>& u_bar, int i);
    double right_calculation(const vector<double>& u_bar, int i);
};


class EulerSolver : public BaseSolver, public WENO5 {

private:
    void conservative_to_avg_state(const vector<double> & Ui, vector<double> & Ui1, double& rho, double& u, double& p, double& c, double& H);
    vector<vector<double> > get_left_eigenvectors(double rho, double u, double c);
    vector<vector<double> > get_right_eigenvectors(double rho, double u, double c);
    vector<double> multiply_matrix_vector(const vector<vector<double> >& M, const vector<double>& V);

public:
    EulerSolver(double gamma);
    vector<double> primitive_to_conservative(double rho, double u, double p);
    void conservative_to_primitive(const vector<double>& U, double& rho, double& u, double& p);
    vector<double> flux(const vector<double>& U);
    vector<double> numerical_flux_Euler(const vector<double>& U_minus,const vector<double>& U_plus);
    vector<double> numerical_flux_HLL(const vector<double>& U_L, const vector<double>& U_R);
    vector< vector<double> > compute_rhs(const vector<vector<double> >& U_bar, double dx);
    //vector< vector<double> > compute_rhs(const vector<vector<double> >& U_bar, double dx);
};

void apply_bc_sod(vector<vector<double> >& U);
void apply_bc_lax(vector<vector<double> >& U);

#endif
