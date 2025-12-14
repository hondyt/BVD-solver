#include "WENO_liner.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
using namespace std;

//===============//
//-----WENO------//
//===============//

double WENO::phi_linear5(const std::vector<double>& q){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    q_pos_half = d0*q0 + d1*q1 + d2*q2;

    return q_pos_half; 
}

double WENO::phi_wenoJS(const vector<double>& q){

    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
                + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
    beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
                + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
    beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
                + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);


    w0_tilde = 0.1/((eps + beta_0)*(eps + beta_0));
    w1_tilde = 0.6/((eps + beta_1)*(eps + beta_1));
    w2_tilde = 0.3/((eps + beta_2)*(eps + beta_2));

    w0 = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w1 = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w2 = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

    q_pos_half = w0*q0 + w1*q1 + w2*q2;

    return q_pos_half;
};

double WENO::phi_wenoZ(const vector<double>& q){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
                + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
    beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
                + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
    beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
                + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);

    double epsilon = 1e-40;
    double tau = fabs(beta_0 - beta_2);

    w0_tilde = 0.1 * (1 + (tau / (beta_0 + epsilon)) * (tau / (beta_0 + epsilon)));
    w1_tilde = 0.6 * (1 + (tau / (beta_1 + epsilon)) * (tau / (beta_1 + epsilon)));
    w2_tilde = 0.3 * (1 + (tau / (beta_2 + epsilon)) * (tau / (beta_2 + epsilon)));

    w0 = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w1 = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w2 = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

    q_pos_half = w0*q0 + w1*q1 + w2*q2;

    return q_pos_half;
};

double WENO::phi_wenoZplus(const std::vector<double>& q, double dx){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
                + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
    beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
                + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
    beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
                + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);
    
    double tau5 = fabs(beta_2 - beta_0);
    
    const double epsilon = 1e-40;
    const double p = 2;
    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    // 6. ξ_k, η_k
    double xi0  = (tau5 + epsilon) / (beta_0 + epsilon);
    double xi1  = (tau5 + epsilon) / (beta_1 + epsilon);
    double xi2  = (tau5 + epsilon) / (beta_2 + epsilon);

    double eta0 = 1.0 / xi0;
    double eta1 = 1.0 / xi1;
    double eta2 = 1.0 / xi2;

    // 7. λ の設定（Acker の提案: λ = Δx^{2/3}）
    double lambda = pow(dx, 2.0/3.0);

    double a0 = d0 * (1.0 + pow(xi0, p) + lambda * eta0);
    double a1 = d1 * (1.0 + pow(xi1, p) + lambda * eta1);
    double a2 = d2 * (1.0 + pow(xi2, p) + lambda * eta2);

    double asum = a0 + a1 + a2;
    w0 = a0 / asum;
    w1 = a1 / asum;
    w2 = a2 / asum;
    
    q_pos_half = w0*q0 + w1*q1 + w2*q2;
    
    return q_pos_half;
};

double WENO::phi_wenoZplusM(const std::vector<double>& q){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
                + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
    beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
                + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
    beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
                + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);
    
    double tau5 = fabs(beta_2 - beta_0);
    
    const double epsilon = 1e-40;
    const double p = 2;
    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    // 6. ξ_k, η_k
    double xi0  = (tau5 + epsilon) / (beta_0 + epsilon);
    double xi1  = (tau5 + epsilon) / (beta_1 + epsilon);
    double xi2  = (tau5 + epsilon) / (beta_2 + epsilon);

    double eta0 = 1.0 / xi0;
    double eta1 = 1.0 / xi1;
    double eta2 = 1.0 / xi2;

    double eta0M = pow(eta0, 0.5);
    double eta1M = pow(eta1, 0.5);
    double eta2M = pow(eta2, 0.5);

    const double lambda = 579.0;
    double xi_min = min({xi0, xi1, xi2});

    double num_xi = d0*(1+xi0*xi0) + d1*(1+xi1*xi1) + d2*(1+xi2*xi2);
    double z = (1 + xi_min*xi_min)/(num_xi);
    double lambda_M = lambda * z;

    double a0 = d0 * (1.0 + pow(xi0, p) + lambda_M * eta0M);
    double a1 = d1 * (1.0 + pow(xi1, p) + lambda_M * eta1M);
    double a2 = d2 * (1.0 + pow(xi2, p) + lambda_M * eta2M);

    double asum = a0 + a1 + a2;
    w0 = a0 / asum;
    w1 = a1 / asum;
    w2 = a2 / asum;
    
    q_pos_half = w0*q0 + w1*q1 + w2*q2;
    
    return q_pos_half;
};

double WENO::phi_wenoM(const vector<double>& q){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0_JS,w1_JS,w2_JS;
    double q_pos_half;

    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
                + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
    beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
                + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
    beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
                + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);

    w0_tilde = d0/((eps + beta_0)*(eps + beta_0));
    w1_tilde = d1/((eps + beta_1)*(eps + beta_1));
    w2_tilde = d2/((eps + beta_2)*(eps + beta_2));

    w0_JS = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w1_JS = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w2_JS = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

    //=========
    // mapping
    //=========
    auto g = [](double w, double d)-> double{
        double num = w * (d + d*d - 3*d*w +w*w);
        double den = d*d + w * (1 - 2*d);

        return num/den;
    };

    double w0_m = g(w0_JS, d0);
    double w1_m = g(w1_JS, d1);
    double w2_m = g(w2_JS, d2);

    double w_sum = w0_m + w1_m + w2_m;
    double w0 = w0_m / w_sum;
    double w1 = w1_m / w_sum;
    double w2 = w2_m / w_sum;

    q_pos_half = w0*q0 + w1*q1 + w2*q2;

    return q_pos_half;

};

double WENO::phi_wenoAO(const vector<double>& q){
    double q_r5;
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta1,beta2,beta3;
    double w3_r5, w1, w2, w3;
    double w3_r5_tilde, w1_tilde, w2_tilde, w3_tilde;
    double q_pos_half;

    q_i_m2 = q[0];
    q_i_m1 = q[1];
    q_i    = q[2];
    q_i_p1 = q[3];
    q_i_p2 = q[4];

    q_r5 = phi_linear5(q);
    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    double gamma_hi = 0.85, gamma_lo = 0.85;

    double gamma3_r5 = gamma_hi;
    double gamma1 = (1-gamma_hi)*(1-gamma_lo)/2;
    double gamma2 = (1-gamma_hi)*gamma_lo;
    double gamma3 = (1-gamma_hi)*(1-gamma_lo)/2;

    double ux  = (-82.0*q_i_m1 + 11.0*q_i_m2 + 82.0*q_i_p1 - 11.0*q_i_p2)/120.0;
    double ux2 = (40.0*q_i_m1 - 3.0*q_i_m2 - 74.0*q_i + 40*q_i_p1 - 3.0*q_i_p2)/56.0;
    double ux3 = (2.0*q_i_m1 - q_i_m2 - 2.0*q_i_p1 + q_i_p2)/12.0;
    double ux4 = (-4.0*q_i_m1 + q_i_m2 + 6*q_i - 4.0*q_i_p1 + q_i_p2)/24.0;

    double beta3_r5 = (ux + ux3/10.0)*(ux + ux3/10.0) 
                        + (13.0/3.0)*(ux2+(123.0*ux4)/455.0)*(ux2+(123.0*ux4)/455.0) 
                        + (781.0/20.0)*ux3*ux3
                        + (1421461.0/2275.0)*ux4*ux4;

    double ux_1 = -2*q_i_m1 + (q_i_m2)/2 + 3*q_i/2;
    double ux_1_2 = (q_i_m2 - 2*q_i_m1 + q_i)/2;
    double ux_2 = (q_i_p1 - q_i_m1)/2;
    double ux_2_2 = (q_i_p1 -2*q_i + q_i_m1)/2;
    double ux_3 = -3*q_i/2 + 2*q_i_p1 - q_i_p2/2;
    double ux_3_2 = (q_i - 2*q_i_p1 + q_i_p2)/2;

    beta1 = (ux_1)*(ux_1) + 13*ux_1_2*ux_1_2/3;
    beta2 = (ux_2)*(ux_2) + 13*ux_2_2*ux_2_2/3;
    beta3 = (ux_3)*(ux_3) + 13*ux_3_2*ux_3_2/3;
    
    double epsilon = 1e-40;
    double tau = (fabs(beta3_r5- beta1) + fabs(beta3_r5- beta2) +fabs(beta3_r5- beta3))/3;

    
    w3_r5 = gamma3_r5 * (1 + (tau*tau/((beta3_r5+epsilon)*(beta3_r5+epsilon))));
    w1 = gamma1 * (1 + (tau*tau/((beta1+epsilon) * (beta1+epsilon))));
    w2 = gamma2 * (1 + (tau*tau/((beta2+epsilon) * (beta2+epsilon))));
    w3 = gamma3 * (1 + (tau*tau/((beta3+epsilon) * (beta3+epsilon))));

    double w_sum = w3_r5 + w1 + w2 + w3;
    w3_r5_tilde = w3_r5/w_sum;
    w1_tilde = w1/w_sum;
    w2_tilde = w2/w_sum;
    w3_tilde = w3/w_sum;

    q_pos_half = (w3_r5_tilde/gamma3_r5) * (q_r5 - gamma1*q0- gamma2*q1 - gamma3*q2) + w1_tilde*q0 + w2_tilde*q1 + w3_tilde*q2;

    return q_pos_half;
};


AdvectionSolver::AdvectionSolver(int N_, double a_, const string& left, const string& right)
: a(a_), leftBC(left), rightBC(right)
{
    const int ng = 3;
    N = N_;
    u.assign(N, 0.0);
    X_coords.assign(N, 0.0);
    dx = 0.0;
    final_time = 0.0;
}


vector<double> AdvectionSolver::reconstruct_flux_half(
        const vector<double>& q,
        const string& scheme){

    const int stencilSize = 5;
    const int ng = 3;
    const int N = q.size();
    const int N_half = N - 2*ng + 1;
    const double s = max_wavespeed();

    vector<double> flux_half(vector<double>(N_half,0.0));

    for(int i=0;i<N_half;++i){

        vector<double> q_plus(vector<double>(stencilSize,0.0));
        vector<double> q_minus(vector<double>(stencilSize,0.0));

        int iL = (ng - 1) + i;
        int iR = iL + 1;

        for (int j = 0; j < stencilSize; ++j){
            q_plus[j]  = q[iL - 2 + j];
            q_minus[j] = q[iR - 2 + j];
        }

        auto reconstruct = [&](const vector<double>& stencil)->double{
            if(scheme == "WENO-JS"){
                return phi_wenoJS(stencil);
            } else if (scheme == "WENO-Z") {
                return phi_wenoZ(stencil);
            } else if (scheme == "WENO-Zplus") {
                return phi_wenoZplus(stencil, dx);
            } else if (scheme == "WENO-ZplusM"){
                return phi_wenoZplusM(stencil);
            } else if (scheme == "WENO-M") {
                return phi_wenoM(stencil);
            } else if (scheme == "WENO-AO"){
                return phi_wenoAO(stencil);
            } else{
                return phi_wenoJS(stencil);
            }
        };

        double qL = reconstruct(vector<double>(q_plus));
        double qR = reconstruct(vector<double>(q_minus.rbegin(), q_minus.rend()));

        //==============
        //Lax-Friedrichs
        //==============
        double fL = flux(qL);
        double fR = flux(qR);

        flux_half[i] = 0.5 * (fL + fR - s * (qR - qL));
    }

    return flux_half;

};

void AdvectionSolver::initialize(const string& type, double X_min, double X_max)
{
    const int ng = 3;
    const int N  = u.size();
    const int Nin = N - 2*ng;

    dx = (X_max - X_min) / double(Nin);

    X_coords.assign(N, 0.0);
    for (int i = ng; i < N - ng; ++i) {
        int ip = i - ng;
        X_coords[i] = X_min + (ip + 0.5) * dx;
    }
    // ghost の座標（等間隔で外挿）
    for (int g = 1; g <= ng; ++g) {
        X_coords[ng - g] = X_coords[ng] - g * dx;
        X_coords[N - ng - 1 + g] = X_coords[N - ng - 1] + g * dx;
    }

    auto u0 = [&](double x)->double {
        const double L = (X_max - X_min);
        const double xi = (x - X_min) / L;

        if (type == "Sine" || type == "sine") {
            return sin(2.0 * M_PI * xi);
        }
        if (type == "Gaussian" || type == "gaussian") {
            double x0 = 0.5 * (X_min + X_max);
            double sig = 0.08 * L;
            double r = (x - x0) / sig;
            return exp(-0.5 * r * r);
        }
        if (type == "Square" || type == "square") {
            return (xi > 0.35 && xi < 0.65) ? 1.0 : 0.0;
        }
        // デフォルト
        return sin(2.0 * M_PI * xi);
    };

    for (int i = 0; i < N; ++i) {
        u[i] = u0(X_coords[i]);
    }

    apply_BC(u, leftBC, rightBC);

    cout << "Initial condition (advection) generated successfully.\n";
}


void AdvectionSolver::apply_BC(vector<double>& q,
                              const string& left_bc,
                              const string& right_bc)
{
    const int ng = 3;
    const int N  = (int)q.size();
    const int Nin = N - 2*ng;

    //
    auto periodic = [&](bool left){
        if (left) {
            for (int g=0; g<ng; ++g) q[g] = q[Nin + g];
        } else {
            for (int g=0; g<ng; ++g) q[ng + Nin + g] = q[ng + g];
        }
    };

    auto neumann = [&](bool left){
        if (left) {
            for (int g=0; g<ng; ++g) q[g] = q[ng];
        } else {
            for (int g=0; g<ng; ++g) q[ng + Nin + g] = q[ng + Nin - 1];
        }
    };

    auto inflow0 = [&](bool left){
        if (left) {
            for (int g=0; g<ng; ++g) q[g] = 0.0;
        } else {
            for (int g=0; g<ng; ++g) q[ng + Nin + g] = 0.0;
        }
    };

    auto apply_one = [&](bool left, const string& bc){
        if (bc == "Periodic" || bc == "periodic") { periodic(left); return; }
        if (bc == "Neumann" || bc == "neumann" || bc == "Outflow" || bc == "outflow") { neumann(left); return; }
        if (bc == "Inflow0" || bc == "inflow0") { inflow0(left); return; }

        neumann(left);
    };

    apply_one(true, left_bc);
    apply_one(false, right_bc);
}



vector<double> AdvectionSolver::compute_RHS(const vector<double>& q, double dx, 
                        const string& left_bc, const string& right_bc, const string& scheme){

    const int ng    = 3;
    const int N     = u.size();
    const int Nin   = N - 2*ng;        // 物理セル数 (例: 494)
    const int N_half = Nin + 1;         // 物理界面数 (例: 495)

    auto Fhalf = reconstruct_flux_half(q, scheme);
    vector<double> rhs(Nin,0.0);

    for(int i=0; i<Nin; ++i){
        rhs[i] = -(Fhalf[i+1] - Fhalf[i]) / dx;
    }

    return rhs;

};

void AdvectionSolver::compute_exact_advection(
    const string& type,
    const vector<double>& X,
    double t,
    vector<double>& u_e
) const
{
    const int ng = 3;
    const int N  = (int)X.size();
    const int Nin = N - 2*ng;

    // 物理領域をセル端基準で復元
    double X_min = X[ng] - 0.5*dx;
    double X_max = X[ng + Nin - 1] + 0.5*dx;
    double L = X_max - X_min;

    auto u0 = [&](double x)->double {
        const double xi = (x - X_min) / L;

        if (type == "Sine" || type == "sine") {
            return sin(2.0 * M_PI * xi);
        }
        if (type == "Gaussian" || type == "gaussian") {
            double x0 = 0.5 * (X_min + X_max);
            double sig = 0.08 * L;
            double r = (x - x0) / sig;
            return exp(-0.5 * r * r);
        }
        if (type == "Square" || type == "square") {
            return (xi > 0.35 && xi < 0.65) ? 1.0 : 0.0;
        }
        return sin(2.0 * M_PI * xi);
    };

    u_e.assign(N, 0.0);

    const bool periodic =
        (leftBC == "Periodic" || leftBC == "periodic") &&
        (rightBC == "Periodic" || rightBC == "periodic");

    for (int i = 0; i < N; ++i) {
        double xs = X[i] - a * t;

        if (periodic) {
            // wrap into [X_min, X_max)
            double s = (xs - X_min) / L;
            s -= floor(s);
            xs = X_min + s * L;
        } else {
            // outflow想定：領域外は端に張り付け
            if (xs < X_min) xs = X_min;
            if (xs > X_max) xs = X_max;
        }

        u_e[i] = u0(xs);
    }
}


void AdvectionSolver::run(double CFL, double t_end, const std::string& scheme){
    const int ng = 3;
    const int N  = u.size();
    const int Nin = N - 2 * ng;

    vector<double>  q  = u;              // 作業用 (RKの基点状態)
    vector<double>  q1 = u, q2 = u;      // RKの中間状態

    double time = 0.0;
    int step = 0;
  
    while (time < t_end)
    {   
        double ws_max = max_wavespeed();
        double dt_CFL = CFL * dx / ws_max; // CFL制限された安定なdt
        
        double dt_rem = t_end - time;
        double dt_exec = min(dt_CFL, dt_rem);

        if (dt_exec < 1e-12) {
             break; 
        }

        // --- 3. RK3ステップを実行 (dt_execを使用) ---

        // RK3-1
        apply_BC(q, leftBC, rightBC);
        auto L0 = compute_RHS(q, dx, leftBC, rightBC, scheme); 
        for(int i=0;i<Nin;i++)
            q1[i+ng] = q[i+ng] + dt_exec * L0[i];

        // RK3-2
        apply_BC(q1, leftBC, rightBC);
        auto L1 = compute_RHS(q1, dx, leftBC, rightBC, scheme); 
        for(int i=0;i<Nin;i++)
            q2[i+ng] = 0.75*q[i+ng] + 0.25*(q1[i+ng] + dt_exec * L1[i]);

        // RK3-3
        apply_BC(q2, leftBC, rightBC);
        auto L2 = compute_RHS(q2, dx, leftBC, rightBC, scheme); 
        for(int i=0;i<Nin;i++)
            q[i+ng] = (1.0/3.0)*q[i+ng] + (2.0/3.0)*(q2[i+ng] + dt_exec * L2[i]);

        apply_BC(q, leftBC, rightBC);


        time += dt_exec;
        step++;

        cout << "Step = " << step
             << ", dt = " << dt_exec
             << ", time = " << time << endl;
    }

    u = q;
    this->final_time = time;
};

void AdvectionSolver::save_results(const std::string& filename, const std::string& type) const{
    const int ng = 3;
    const int N = u.size();
    ofstream outfile(filename);

    if (!outfile.is_open()) {
        cerr << "Error: Could not open file " << filename << " for writing.\n";
        return;
    }

    outfile << "X,Scalar,Exact\n";
    vector<double> u_e;
    compute_exact_advection(type, X_coords, final_time, u_e);

    
    // 物理セル（ngからN-ng-1まで）のみを出力
    for (int i = ng; i < N - ng; ++i) {
        
        // 物理量の計算
        double scalar = u[i];
        double exact  = u_e[i];
        
        outfile << fixed << setprecision(10) 
                << X_coords[i] << ","
                << scalar << ","
                << exact <<"\n" ;
    }

    outfile.close();
    cout << "Final results saved to " << filename << endl;
}