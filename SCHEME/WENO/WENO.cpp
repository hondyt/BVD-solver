#include "WENO.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
using namespace std;

inline void debug_check_min_state(
    const vector<vector<double> >& q,
    double gamma,
    int step,
    double time
){
    int N = q[0].size();
    double min_rho = 1e30, min_p = 1e30;
    int i_rho = -1, i_p = -1;

    for (int i = 0; i < N; ++i) {
        double rho = q[0][i];
        double mom = q[1][i];
        double E   = q[2][i];

        double u = mom / rho;
        double p = (gamma - 1.0) * (E - 0.5 * rho * u * u);

        if (rho < min_rho) {
            min_rho = rho;
            i_rho   = i;
        }
        if (p < min_p) {
            min_p = p;
            i_p   = i;
        }
    }

    cerr << "[DEBUG] step=" << step
         << " time=" << time
         << "  min(rho)=" << min_rho << " at i=" << i_rho
         << "  min(p)="   << min_p   << " at i=" << i_p << endl;

    // 危険しきい値を切ったら詳細を出して止める
    if (min_rho <= 0.0 || min_p <= 0.0) {
        cerr << "***** NEGATIVE STATE DETECTED *****" << endl;
        int i = i_p; // ρが怪しければ i_rho に変えてもよい
        cerr << "  i = " << i << endl;

        double rho = q[0][i];
        double mom = q[1][i];
        double E   = q[2][i];
        double u   = mom / rho;
        double p   = (gamma - 1.0) * (E - 0.5 * rho * u * u);

        cerr << "  rho = " << rho << endl;
        cerr << "  mom = " << mom << endl;
        cerr << "  E   = " << E   << endl;
        cerr << "  u   = " << u   << endl;
        cerr << "  p   = " << p   << endl;

        // 近傍も見たい場合
        cerr << "  --- local stencil ---" << endl;
        for (int j = i-3; j <= i+3; ++j) {
            if (j < 0 || j >= N) continue;
            double r2 = q[0][j];
            double m2 = q[1][j];
            double E2 = q[2][j];
            double u2 = m2 / r2;
            double p2 = (gamma - 1.0) * (E2 - 0.5 * r2 * u2 * u2);
            cerr << "   j=" << j
                 << "  rho=" << r2
                 << "  u="   << u2
                 << "  p="   << p2 << endl;
        }

        exit(EXIT_FAILURE);
    }
}


//q: 3*N の行列で定義
//6*3に変換することに注意
static inline void take_col_stencil(const vector<vector<double> >& A, int i0, int m, vector<vector<double> >& out){
    out.assign(m, vector<double>(3));
    for (int s = 0; s < m; ++s){
        out[s][0] = A[0][i0 + s];
        out[s][1] = A[1][i0 + s];
        out[s][2] = A[2][i0 + s];
    }
}

static inline void positivity_limiter_face(
    vector<double>& q_face,
    const vector<double>& q_cell, 
    double gamma,
    double rho_min = 1e-10,
    double p_min   = 1e-10
){
    double rho_c = q_cell[0];
    double mom_c = q_cell[1];
    double E_c   = q_cell[2];

    double u_c = mom_c / rho_c;
    double p_c = (gamma - 1.0) * (E_c - 0.5 * rho_c * u_c * u_c);

    double rho_f = q_face[0];
    double mom_f = q_face[1];
    double E_f   = q_face[2];

    if (!isfinite(rho_f) || rho_f <= 0.0) {
        rho_f = rho_min;
        q_face[0] = rho_f;
    }
    double u_f = mom_f / rho_f;
    double p_f = (gamma - 1.0) * (E_f - 0.5 * rho_f * u_f * u_f);

    double theta = 1.0;

    // --- 密度の positivity 条件から θ を制限 ---
    if (rho_f < rho_min) {
        double t_rho = (rho_c - rho_min) / (rho_c - rho_f);
        theta = min(theta, t_rho);
    }

    // --- 圧力の positivity 条件から θ を制限（線形近似ベース） ---
    if (p_f < p_min) {
        double t_p = (p_c - p_min) / (p_c - p_f);
        theta = min(theta, t_p);
    }

    // θ を [0,1] にクリップ
    if (!isfinite(theta)) theta = 0.0;
    theta = max(0.0, min(1.0, theta));

    // --- 実際のスケーリング ---
    // q_face_new = q_cell + θ (q_face - q_cell)
    for (int m = 0; m < 3; ++m) {
        q_face[m] = theta * (q_face[m] - q_cell[m]) + q_cell[m];
    }
}

//===================
//----BaseSolver-----
//===================

BaseSolver::BaseSolver(double gamma): gamma(gamma){}

//全領域のflux計算
vector<vector<double> > BaseSolver::phys_flux(const vector<vector<double> >& U){

    int N = U[0].size();
    vector<vector<double> > f(3, vector<double>(N,0.0));
    double rho,u,e,p;

    for(int i=0;i<N;++i){
        rho = U[0][i];
        u   = U[1][i] / rho;
        e   = U[2][i];
        p   = (gamma - 1.0) * (e - 0.5 * rho * u * u);

        f[0][i] = rho * u;
        f[1][i] = p + rho * u * u;
        f[2][i] = u * (p + e);
    }

    return f;
};

vector<double>  BaseSolver::flux_cal(const vector<double> & U){
    vector<double> f(3,0.0);
    double rho,u,e,p;

    rho = U[0];
    u   = U[1] / rho;
    e   = U[2];
    p   = (gamma - 1.0) * (e - 0.5 * rho * u * u);

    f[0] = rho * u;
    f[1] = p + rho * u * u;
    f[2] = u * (p + e);

    return f;
};

//局所最大波速
vector<double> BaseSolver::euler_wavespeed(const vector<vector<double> >& U){

    int N = U[0].size();
    vector<double> ws(3, 0.0);

    const double SAFE_SMALL_VAL = 1e-8; 

    double rho,u,e,p,c;
    
    vector<double> u_vals(N), c_vals(N);

    for(int i=0;i<N;++i){
        rho = U[0][i];
        e   = U[2][i];
        
        if (rho < SAFE_SMALL_VAL) rho = SAFE_SMALL_VAL;
        
        u   = U[1][i] / rho;
        
        double E_kin = 0.5 * rho * u * u;
        p   = (gamma - 1.0) * (e - E_kin);
        
        if (p < SAFE_SMALL_VAL) p = SAFE_SMALL_VAL;
        
        c   = sqrt(gamma*p/rho);

        u_vals[i] = u;
        c_vals[i] = c;
    }

    for(int j=0;j<3;++j){
        double max_val = 0.0;
        for(int i=0;i<N;++i){
            double lamda = u_vals[i] + (j-1) * c_vals[i];
            max_val = max(max_val, fabs(lamda));
        }
        ws[j] = max_val;
    }

    return ws;
};

//===============//
//-----WENO------//
//===============//

//f_char_ps:五点のステンシルのフラックスを取り出したもの
double WENO::phi_linear5(const std::vector<double>& q_char_ps){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

    q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
    q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
    q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    q_pos_half = d0*q0 + d1*q1 + d2*q2;

    return q_pos_half; 
}

double WENO::phi_wenoJS(const vector<double>& q_char_ps){

    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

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

double WENO::phi_wenoZ(const vector<double>& q_char_ps){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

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

// double WENO::phi_wenoZplus(const std::vector<double>& q_char_ps){
//     double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
//     double q0,q1,q2;
//     double beta_0,beta_1,beta_2;
//     double w0_tilde, w1_tilde, w2_tilde;
//     double w0,w1,w2;
//     double q_pos_half;

//     q_i_m2 = q_char_ps[0];
//     q_i_m1 = q_char_ps[1];
//     q_i    = q_char_ps[2];
//     q_i_p1 = q_char_ps[3];
//     q_i_p2 = q_char_ps[4];

//     q0 = (1.0/3.0)  * q_i_m2 - (7.0/6.0) * q_i_m1 + (11.0/6.0) * q_i;
//     q1 = (-1.0/6.0) * q_i_m1 + (5.0/6.0) * q_i    + (1.0/3.0)  * q_i_p1;
//     q2 = (1.0/3.0)  * q_i    + (5.0/6.0) * q_i_p1 - (1.0/6.0)  * q_i_p2;

//     beta_0 = (13.0/12.0)*(q_i_m2 - 2*q_i_m1 + q_i) * (q_i_m2 - 2*q_i_m1 + q_i) 
//                 + (1.0/4.0)*(q_i_m2 - 4*q_i_m1 + 3*q_i) * (q_i_m2 - 4*q_i_m1 + 3*q_i);
//     beta_1 = (13.0/12.0)*(q_i_m1 - 2*q_i + q_i_p1)*(q_i_m1 - 2*q_i + q_i_p1) 
//                 + (1.0/4.0)*(q_i_m1 - q_i_p1)*(q_i_m1 - q_i_p1);
//     beta_2 = (13.0/12.0)*(q_i - 2*q_i_p1 + q_i_p2)*(q_i - 2*q_i_p1 + q_i_p2)
//                 + (1.0/4.0)*(3*q_i - 4*q_i_p1 + q_i_p2)*(3*q_i - 4*q_i_p1 + q_i_p2);
    
//     double beta_00 = (q_i_m2 - q_i_m1) * (q_i_m2 - q_i_m1);
//     double beta_01 = (q_i_m1 - q_i)    * (q_i_m1 - q_i);
//     double beta_12 = (q_i - q_i_p1)    * (q_i - q_i_p1);
//     double beta_22 = (q_i_p1 - q_i_p2) * (q_i_p1 - q_i_p2);

//     double tau_N5 = fabs(beta_00 - 3*beta_01 + 3*beta_12 - beta_22)/6;

//     double epsilon = 1e-40;
//     const int q_pow = 1;
    

//     w0_tilde = 0.1 * (1 + pow(tau_N5 / (beta_0 + epsilon), q_pow));
//     w1_tilde = 0.6 * (1 + pow(tau_N5 / (beta_1 + epsilon), q_pow));
//     w2_tilde = 0.3 * (1 + pow(tau_N5 / (beta_2 + epsilon), q_pow));

//     w0 = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
//     w1 = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
//     w2 = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

//     q_pos_half = w0*q0 + w1*q1 + w2*q2;
    
//     return q_pos_half;
// };

double WENO::phi_wenoZplus(const std::vector<double>& q_char_ps, double dx){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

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

double WENO::phi_wenoZplusM(const std::vector<double>& q_char_ps, double dx){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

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


double WENO::phi_wenoM(const vector<double>& q_char_ps){
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0_JS,w1_JS,w2_JS;
    double q_pos_half;

    const double d0 = 0.1;
    const double d1 = 0.6;
    const double d2 = 0.3;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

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

double WENO::phi_wenoAO(const vector<double>& q_char_ps){
    double q_r5;
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;
    double q0,q1,q2;
    double beta1,beta2,beta3;
    double w3_r5, w1, w2, w3;
    double w3_r5_tilde, w1_tilde, w2_tilde, w3_tilde;
    double q_pos_half;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

    q_r5 = phi_linear5(q_char_ps);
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

//=====================//
//----EulerSolver------//
//=====================//

EulerSolver::EulerSolver(int N_, double gamma_, const string &left, const string &right)
    : BaseSolver(gamma_), WENO(), N(N_), dx(0.0), leftBC(left), rightBC(right) {}


// 内部ユーティリティ
// q: conservative variables, f: fluxes, q_st: representative state (cell-averaged)
void EulerSolver::proj_to_char(
    const vector<vector<double> >& q, //6*3
    const vector<double> & q_st, 
    vector<vector<double> >& q_char){

    double rho, u, e, p, c;
    vector<vector<double> > L(3,vector<double>(3,0.0));

   
    const double CHAR_SMALL_VAL = 1e-6;
    const double MIN_SOUND_SPEED = 1e-5; 

    rho = q_st[0];
    if (rho < CHAR_SMALL_VAL) {
        rho = CHAR_SMALL_VAL;
    }

    u = q_st[1] / rho; 
    e = q_st[2];
    
    double E_kin = 0.5 * rho * u * u;
    p = (gamma - 1.0) * (e - E_kin);
    
    if (p < CHAR_SMALL_VAL) {
        p = CHAR_SMALL_VAL;
    }

    c = sqrt(gamma * p / rho);
    
    if (c < MIN_SOUND_SPEED) {
        c = MIN_SOUND_SPEED;
    }
    //=========
    // 修正箇所
    //=========


    L[0][0] = 0.5 * (0.5 * (gamma - 1.0)*(u / c)*(u / c) + (u / c));
    L[1][0] = 1.0 - 0.5 * (gamma - 1.0) * (u / c) * (u / c);
    L[2][0] = 0.5 * (0.5 * (gamma - 1.0) * (u / c)*(u / c) - (u / c));

    L[0][1] = -(0.5 / c) * ((gamma - 1.0) * (u / c) + 1.0);
    L[1][1] = (gamma - 1.0) * u / (c * c);
    L[2][1] = -(0.5 / c)*((gamma - 1.0) * (u / c) - 1.0);

    L[0][2] =  (gamma - 1.0) / (2 * c * c);
    L[1][2] = -(gamma - 1.0) / (c * c);
    L[2][2] =  (gamma - 1.0) / (2 * c * c);

    const size_t ns = q.size();
    q_char.assign(ns, vector<double>(3, 0.0));
    
    //５点をそれぞれ変換i = [0,1,2,3,4]
    for (int i = 0; i < ns; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                q_char[i][j] += L[j][k] * q[i][k];
            }
        }
    }
};



vector<vector<double> > EulerSolver::compute_Char_Flux(
    const vector<vector<double> >& q, 
    const string& scheme
){
    const int stencilSize = 5;
    const int ng = 3;
    const int N = q[0].size();
    const int N_half = N - 2*ng + 1;
    const int N_var = 3;


    //i+1/2　のセル平均値
    vector<vector<double> > q_half(N_var, vector<double>(N_half,0.0));
    for(int j=0;j<N_var;++j){
        for(int i=0;i<N_half;++i){
            q_half[j][i] = 0.5 * (q[j][i+ng-1] + q[j][i+ng]);
        }
    }
    
    const double CHAR_SMALL_VAL = 1e-8;
    const double MIN_SOUND_SPEED = 1e-5;
    vector<array<array<double,3>,3> > R_mat(N_half);
    for(int i=0;i<N_half;++i){

        double rho = q_half[0][i];
        double u_temp = q_half[1][i]; 
        if (rho < CHAR_SMALL_VAL) {
            rho = CHAR_SMALL_VAL;
        }
        double u = u_temp / rho;
        double e   = q_half[2][i];
        double E_kin = 0.5 * rho * u * u;
        double p   = (gamma - 1.0) * (e - E_kin);

        if (p < CHAR_SMALL_VAL) {
            p = CHAR_SMALL_VAL;
        }
        double c   = sqrt(gamma * p / rho);

        //修正箇所
        if (c < MIN_SOUND_SPEED) {
        c = MIN_SOUND_SPEED;
        }
        //修正箇所

        auto &R = R_mat[i];

        R[0][0] = 1.0;
        R[0][1] = 1.0;
        R[0][2] = 1.0;

        R[1][0] = u - c;
        R[1][1] = u;
        R[1][2] = u + c;

        R[2][0] = c * c / (gamma - 1.0) + 0.5 * u * u - u * c;
        R[2][1] = 0.5* u * u;
        R[2][2] = c * c / (gamma - 1.0) + 0.5 * u * u + u * c;
    }

    vector<vector<double> > flux_half(N_half, vector<double>(N_var,0.0));

    for(int i=0;i<N_half;++i){   
        vector<vector<double> > q_stencil;
        take_col_stencil(q, i, stencilSize + 1, q_stencil);

        vector<vector<double> > q_char;
        vector<double> q_mid(3);
        q_mid[0] = q_half[0][i];
        q_mid[1] = q_half[1][i];
        q_mid[2] = q_half[2][i];
        proj_to_char(q_stencil, q_mid, q_char);

        //WENOの再構築の際に取り出しやすくするために、N_var * 5 に設定
        vector<vector<double> > q_plus(N_var, vector<double>(stencilSize,0.0));
        vector<vector<double> > q_minus(N_var, vector<double>(stencilSize,0.0));

        for(int j=0;j<stencilSize;++j){
            for(int k=0;k<N_var;++k){
                q_plus[k][j]  = q_char[j][k];
                q_minus[k][j] = q_char[j+1][k];
            }
        }

        vector<double> qL(3,0.0);
        vector<double> qR(3,0.0);
        vector<double> UL(3,0.0);
        vector<double> UR(3,0.0);
        vector<double> fL(3,0.0);
        vector<double> fR(3,0.0);
        
        //flux_half : N_half*3

        auto reconstruct = [&](const vector<double>& stencil)->double{
            if(scheme == "WENO-JS"){
                return phi_wenoJS(stencil);
            } else if (scheme == "WENO-Z") {
                return phi_wenoZ(stencil);
            } else if (scheme == "WENO-Zplus") {
                return phi_wenoZplus(stencil, dx);
            } else if (scheme == "WENO-ZplusM"){
                return phi_wenoZplusM(stencil, dx);
            } else if (scheme == "WENO-M") {
                return phi_wenoM(stencil);
            } else if (scheme == "WENO-AO"){
                return phi_wenoAO(stencil);
            } else{
                return phi_wenoJS(stencil);
            }
        };


        for(int m=0; m<N_var; ++m){
            qL[m] = reconstruct(vector<double>(q_plus[m]));
            qR[m] = reconstruct(vector<double>(q_minus[m].rbegin(), q_minus[m].rend()));
        }

        //特性変換
        for(int l=0;l<N_var;++l){
            UL[l] = R_mat[i][l][0]*qL[0] + R_mat[i][l][1]*qL[1] + R_mat[i][l][2]*qL[2];
            UR[l] = R_mat[i][l][0]*qR[0] + R_mat[i][l][1]*qR[1] + R_mat[i][l][2]*qR[2];
        }


        int iL = i + ng - 1;
        int iR = i + ng;

        vector<double> q_cell_L = { q[0][iL], q[1][iL], q[2][iL] };
        vector<double> q_cell_R = { q[0][iR], q[1][iR], q[2][iR] };

        positivity_limiter_face(UL, q_cell_L, gamma);
        positivity_limiter_face(UR, q_cell_R, gamma);

        //flux計算
        // UL, UR から波速を計算

        double rhoL = UL[0];
        double rhoR = UR[0];

        if (rhoL < CHAR_SMALL_VAL) rhoL = CHAR_SMALL_VAL;
        if (rhoR < CHAR_SMALL_VAL) rhoR = CHAR_SMALL_VAL;

        double uL   = UL[1] / rhoL;
        double uR   = UR[1] / rhoR;

        double E_kinL = 0.5*rhoL*uL*uL;
        double E_kinR = 0.5*rhoR*uR*uR;
        
        double pL   = (gamma - 1.0) * (UL[2] - E_kinL);
        double pR   = (gamma - 1.0) * (UR[2] - E_kinR);

        if (pL < CHAR_SMALL_VAL) pL = CHAR_SMALL_VAL;
        if (pR < CHAR_SMALL_VAL) pR = CHAR_SMALL_VAL;

        double cL   = sqrt(gamma * pL / rhoL);
        double cR   = sqrt(gamma * pR / rhoR);

        //==============
        //Lax-Friedrichs
        //==============

        double s = max( fabs(uL)+cL, fabs(uR)+cR );
        s = max(s, CHAR_SMALL_VAL);

        fL = flux_cal(UL);
        fR = flux_cal(UR);

        for(int k=0; k<N_var; ++k){
            flux_half[i][k] = 0.5 * (fL[k] + fR[k] - s * (UR[k] - UL[k]));

        }
    }

    return flux_half;
};

//ghost cell のフラックス更新　時間微分値を返す
vector<double> EulerSolver::compute_LeftBoundary_Flux(const vector<vector<double> > &q,  const string &bc_type){

    int N = q[0].size();
    const int N_var = 3;
    vector<double> rho(N, 0.0), u(N, 0.0), p(N, 0.0), c(N, 0.0);
    vector<vector<double> > R(3, vector<double>(3, 0.0));

    for(int i=0;i<N;++i){
        rho[i] = q[0][i];
        u[i]   = q[1][i]/rho[i];
        p[i]   = (gamma - 1.0) * (q[2][i] - 0.5 * rho[i] * u[i] * u[i]);
        c[i]   = sqrt(gamma * p[i] / rho[i]);
    }

    R[0][0] = 1.0;
    R[0][1] = 1.0;
    R[0][2] = 1.0;

    R[1][0] = u[0] - c[0];
    R[1][1] = u[0];
    R[1][2] = u[0] + c[0];

    R[2][0] = (c[0] * c[0] /(gamma - 1.0)) +0.5 * u[0]*u[0] - u[0] * c[0];
    R[2][1] = 0.5 * u[0] * u[0];
    R[2][2] = (c[0] * c[0]/(gamma-1.0)) + 0.5 * u[0] * u[0] + u[0] * c[0];

    double drho_dx, du_dx, dp_dx;

    drho_dx = (-25 * rho[0] + 48 * rho[1] - 36 * rho[2] + 16 * rho[3] - 3 * rho[4]) / (12 * dx);
    
    du_dx =   (-25 * u[0]   + 48 * u[1]   - 36 * u[2]   + 16 * u[3]   - 3 * u[4])   / (12 * dx);

    dp_dx =   (-25 * p[0]   + 48 * p[1]   - 36 * p[2]   + 16 * p[3]   - 3 * p[4])   / (12 * dx);

    vector<double>  f(3, 1.0);
    for(int j=0;j<N_var;++j){
        if(R[1][j] > 0) f[j] = 0;
    }

    vector<double> L(3, 0.0);

    L[0] = f[0] * (u[0] - c[0]) * (dp_dx- rho[0] * c[0] * du_dx) / (2 * c[0] * c[0]);
    L[1] = f[1] * u[0] * (drho_dx - dp_dx /(c[0] * c[0]));
    L[2] = f[2] * (u[0] +c[0]) * (dp_dx + rho[0] * c[0] * du_dx)/(2 * c[0] * c[0]);

    if(bc_type == "Wall") L[2] = L[0];
    else if (bc_type == "Force-Free") L[2] = L[0] + 2 * rho[0] * c[0] * (u[0] * du_dx);

    vector<double> dq_dt(3,0.0);

    for(int i=0;i<N_var;++i){
        for(int j=0;j<N_var;++j){
            dq_dt[i] -= R[i][j] * L[j];
        }
    }


    if (bc_type == "Neumann") dq_dt.assign(3, 0.0);

    return dq_dt;

};

vector<double> EulerSolver::compute_RightBoundary_Flux(const vector<vector<double> > &q,  const string &bc_type){

    int N = q[0].size();
    const int N_var = 3;
    vector<double> rho(N, 0.0), u(N, 0.0), p(N, 0.0), c(N, 0.0);
    vector<vector<double> > R(3, vector<double>(3, 0.0));

    for(int i=0;i<N;++i){
        rho[i] = q[0][i];
        u[i]   = q[1][i]/rho[i];
        p[i]   = (gamma - 1.0) * (q[2][i] - 0.5 * rho[i] * u[i] * u[i]);
        c[i]   = sqrt(gamma * p[i] / rho[i]);
    }

    R[0][0] = 1.0;
    R[0][1] = 1.0;
    R[0][2] = 1.0;

    R[1][0] = u[N-1] - c[N-1];
    R[1][1] = u[N-1];
    R[1][2] = u[N-1] + c[N-1];

    R[2][0] = (c[N-1] * c[N-1] /(gamma - 1.0)) +0.5 * u[N-1]*u[N-1] - u[N-1] * c[N-1];
    R[2][1] = 0.5 * u[N-1] * u[N-1];
    R[2][2] = (c[N-1] * c[N-1]/(gamma-1.0)) + 0.5 * u[N-1] * u[N-1] + u[N-1] * c[N-1];

    double drho_dx, du_dx, dp_dx;

    drho_dx = (3 * rho[N-5] - 16 * rho[N-4] + 36 * rho[N-3] - 48 * rho[N-2] + 25 * rho[N-1]) / (12 * dx);

    dp_dx   = (3 * p[N-5]   - 16 * p[N-4]   + 36 * p[N-3]   - 48 * p[N-2]   + 25 * p[N-1])   / (12 * dx);

    du_dx   = (3 * u[N-5]   - 16 * u[N-4]   + 36 * u[N-3]   - 48 * u[N-2]   + 25 * u[N-1])   / (12 * dx);

    vector<double>  f(3, 1.0);
    for(int j=0;j<N_var;++j){
        if(R[1][j] < 0.0) f[j] = 0.0;
    }

    vector<double> L(3, 0.0);

    L[0] = f[0] * (u[N-1] - c[N-1]) * (dp_dx- rho[N-1] * c[N-1] * du_dx) / (2 * c[N-1] * c[N-1]);
    L[1] = f[1] * u[N-1] * (drho_dx - dp_dx /(c[N-1] * c[N-1]));
    L[2] = f[2] * (u[N-1] +c[N-1]) * (dp_dx + rho[N-1] * c[N-1] * du_dx) / (2 * c[N-1] * c[N-1]);

    if (bc_type == "Wall") L[0] = L[2];
    else if  (bc_type == "Force-Free") L[0] = L[2] - 2 * rho[N-1] * c[N-1] * (u[N-1] * du_dx);

    vector<double> dq_dt(3,0.0);

    for(int i=0;i<N_var;++i){
        for(int j=0;j<N_var;++j){
            dq_dt[i] -= R[i][j] * L[j];
        }
    }

    if (bc_type == "Neumann") dq_dt.assign(3, 0.0);

    return dq_dt;
};


//初期条件(sod,lax.123,Shockdensity,blastwave)
void EulerSolver::initialize(const string& type, double X_min, double X_max){

    const int ng = 3;
    double R = 286.9;
    double x0 = 0.0, x1 = 0.0;
    double rho1, u1, p1, rho4, u4, p4, rho6=0, u6=0, p6=0;
    double T1 = 0.0, T4 = 0.0, T6 = 0.0;


    this->X_coords.assign(N, 0.0);
    vector<double>& X = this->X_coords;

    this -> dx = (X_max - X_min) / (N - 2*ng - 1);

    for (int i = ng; i < N - ng; ++i) X[i] = X_min + (i - ng) * this -> dx;

    double dx_ghost = X[4] - X[3];

    for(int i=0;i<ng;++i){
        X[i] = X_min + (i - 3) * dx_ghost;
        X[N-(i+1)] = X_max + (3 - i) * dx_ghost;
    }

    

    vector<double> rho(N, 0.0), u(N, 0.0), P(N, 0.0), T(N, 0.0);
    
    if(type == "Sod"){

        rho1 = 1.0; u1 = 0; p1 = 1;
        rho4 = 0.125;   u4 = 0; p4 = 0.1;

    } else if (type == "Lax"){

        rho1 = 0.445; u1 = 0.698; p1 = 3.528;
        rho4 = 0.5;   u4 = 0.0;   p4 = 0.5710;

    } else if (type == "123"){

        rho1 = 1.0; u1 = -2.0; p1 = 0.4;
        rho4 = 1.0; u4 = 2.0;  p4 = 0.4;

    } else if (type ==  "Shockdensity"){

        rho1 = 3.857143; u1 = 2.629369; p1 = 31.0/3.0;
        rho4 = 1.0;      u4 = 0.0;      p4 = 1.0;
        x0 = -4.0;

    } else if (type == "blastwave"){

        rho1 = 1.0; u1 = 0.0; p1 = 1000.0;
        rho4 = 1.0; u4 = 0.0; p4 = 0.01;
        rho6 = 1.0; u6 = 0.0; p6 = 100.0;
        x0 = 0.1; x1 = 0.9;
        T6 = p6 / (R * rho6);

    }

    T1 = p1 / (R * rho1);
    T4 = p4 / (R * rho4);

    for(int i=0;i<N;++i){
        if (type == "blastwave"){

            if (X[i] <= x0){
                P[i] = p1;
                T[i] = T1;
                u[i] = u1;
            } else if (X[i] <= x1){
                P[i] = p4;
                T[i] = T4;
                u[i] = u4;
            }else {
                P[i] = p6;
                T[i] = T6;
                u[i] = u6;
            }

            rho[i] = P[i] / (R * T[i]);
        }

        else if(type == "Shockdensity"){
            if (X[i] <= x0){
                P[i] = p1;
                T[i] = T1;
                u[i] = u1;
                rho[i] = P[i] / (R * T[i]);
            }else{
                P[i] = p4;
                T[i] = T4;
                u[i] = u4;
                rho[i] = 1 + 0.2 * sin(5 * X[i]);
            }
        } 
        
        else{
            if (X[i] <= x0){
                P[i] = p1;
                T[i] = T1;
                u[i] = u1;
            }else{
                P[i] = p4;
                T[i] = T4;
                u[i] = u4;
            }
            rho[i] = P[i] / (R * T[i]);
        }
    }

    U.assign(3, vector<double>(N, 0.0));
    for(int i=0;i<N;++i){
        U[0][i] = rho[i];
        U[1][i] = rho[i] * u[i];
        U[2][i] = P[i] / (gamma - 1.0) + 0.5 * rho[i] * u[i] * u[i];
    }
    
    cout << "Intiial condition generated successfully." << endl;
    
};

//update ghost cell
void EulerSolver::apply_BC(
    vector<vector<double> > &q, 
    const string &left_bc, 
    const string &right_bc
){
    const int ng = 3;
    
    const double BC_SMALL = 1e-6;

    if (left_bc == "Wall"){
        for(int i=0;i<ng;++i){
            q[0][2-i] = q[0][i+4];
            q[1][2-i] = -q[1][i+4];
            q[2][2-i] = q[2][i+4];
        }
    
    }else if (left_bc == "Neumann"){
        for(int i=0;i<ng;++i){
            for(int j=0;j<3;++j){
                q[j][2-i] = q[j][3];
            }
        }        
    } else for(int i=0;i<ng;++i){
        for(int j=0;j<3;++j){
            q[j][2-i]= pow((10 * (i + 1)),10);
        }
    }


    if (right_bc == "Wall"){
        for(int i=0;i<ng;++i){
            q[0][N-(3-i)] = q[0][N-(i+5)];
            q[1][N-(3-i)] = -q[1][N-(i+5)];
            q[2][N-(3-i)] = q[2][N-(i+5)];
        }
    } else if (right_bc == "Neumann"){
        for(int i=0;i<ng;++i){
            for(int j=0;j<3;++j){
                q[j][N-(3-i)] = q[j][N-4];
            }
        }
    } else{
        for(int i=0;i<ng;++i){
            for(int j=0;j<3;++j){
                q[j][N-(3-i)] = pow((10 * (i + 1)),10);
            }
        }
    }
};


//rhs
vector<vector<double> > EulerSolver::compute_RHS(
    const vector<vector<double> >& q,
    double dx, 
    const string &left_bc, 
    const string &right_bc, 
    const string &scheme
){
    const int ng    = 3;
    const int N     = q[0].size();
    const int Nin   = N - 2*ng;        // 物理セル数 (例: 494)
    const int N_half = Nin + 1;         // 物理界面数 (例: 495)　境界条件は別で設定　ノイマン条件の時は初期値で０を代入　壁条件の時は、i_start i_end　を拡張
    const int N_var = 3;

    //f_state N_half * 3
    auto f_state = compute_Char_Flux(q,scheme);

    //rhsのサイズをNin(494)
    //界面値の傾きを取るため物理セル数に一致
    vector<vector<double> > rhs(Nin, vector<double>(N_var,0.0));

    
    // 4a) 左端の特性境界（q_cons[3:8] → 5点）
    {
        vector<vector<double> > qL(N_var, vector<double>(5));
        for (int k = 0; k < N_var; ++k)
            for (int s = 0; s < 5; ++s)
                qL[k][s] = q[k][3 + s];
        auto Ldot = compute_LeftBoundary_Flux(qL, left_bc);
        for (int k = 0; k < N_var; ++k) rhs[0][k] = Ldot[k];
    }

    // 4b) 右端の特性境界（q_cons[-8:-3] → 5点 = N-8..N-4）
    {
        vector<vector<double> > qR(N_var, vector<double>(5));
        for (int k = 0; k < N_var; ++k)
            for (int s = 0; s < 5; ++s)
                qR[k][s] = q[k][N - 8 + s];
        auto Rdot = compute_RightBoundary_Flux(qR, right_bc);
        for (int k = 0; k < N_var; ++k) rhs[Nin - 1][k] = Rdot[k]; 
    }

    int i_start = 1;           // 物理セル index（0..Nin-1）。Wall/Force-Freeは1から
    int i_end   = Nin - 1;     // Wall/Force-FreeはNin-2までループ (i < Nin-1)

    // Neumann境界の処理
    if (left_bc  == "Neumann") i_start -= 1; // i_start=0
    if (right_bc == "Neumann") i_end   += 1; // i_end=Nin (i < Nin)

    for (int i = i_start; i < i_end; ++i){
        for (int k = 0; k < N_var; ++k){
            rhs[i][k] = -(f_state[i+1][k] - f_state[i][k]) / dx;    
        }
    }

    return rhs;
};


// =============================================================
//  Riemann Exact Solver for Sod / Lax / 123 Problem
//  Based on Toro "Riemann Solvers and Numerical Methods"
// =============================================================


namespace {

// f_shock(p) : 衝撃波の関係式 f(p)
double f_shock(double p, double pK, double rhoK, double gamma) {
    double AK = 2.0 / ((gamma + 1.0) * rhoK);
    double BK = (gamma - 1.0) / (gamma + 1.0) * pK;
    return (p - pK) * std::sqrt(AK / (p + BK));
}

// f_rarefaction(p) : 膨張波の関係式 f(p)
double f_rarefaction(double p, double pK, double rhoK, double gamma) {
    double cK = std::sqrt(gamma * pK / rhoK);
    return (2.0 * cK / (gamma - 1.0)) *
           (std::pow(p / pK, (gamma - 1.0) / (2.0 * gamma)) - 1.0);
}

// 波のタイプを決めて f(p) を返す
double f_func(double p, double pK, double rhoK, double gamma){
    // p*がPKより大きければ衝撃波、小さければ膨張波
    if (p > pK) return f_shock(p, pK, rhoK, gamma);
    else       return f_rarefaction(p, pK, rhoK, gamma);
}

} // namespace

//===========
//---厳密解---
//===========
void EulerSolver::compute_exact_riemann(
    const string& type,
    const vector<double>& X,
    double t,
    vector<double>& rho_e,
    vector<double>& u_e,
    vector<double>& P_e
) const {
    int N = X.size();
    rho_e.assign(N, 0.0);
    u_e.assign(N, 0.0);
    P_e.assign(N, 0.0);

    // t=0の場合は初期条件を返す（X_coordsの中央を0.0と仮定）
    if (t < 1e-12) {
        // ... (初期条件の処理は省略。メイン関数側の処理と連携させること)
        return;
    }

    // --------------------------
    // 初期条件のセット
    // --------------------------
    double rhoL, uL, pL;
    double rhoR, uR, pR;
    double x0 = 0.0; // 初期不連続面の位置

    if (type == "Sod") {
        rhoL = 1.0;    uL = 0.0;    pL = 1.0;
        rhoR = 0.125;  uR = 0.0;    pR = 0.1;
    } 
    else if (type == "Lax") {
        rhoL = 0.445;  uL = 0.698;  pL = 3.528;
        rhoR = 0.5;    uR = 0.0;    pR = 0.571;
    }
    else if (type == "123") {
        rhoL = 1.0;    uL = -2.0;   pL = 0.4;
        rhoR = 1.0;    uR =  2.0;   pR = 0.4;
    }
    else {
        // exact解がないケース
        return;
    }
    
    // 音速の事前計算
    double cL = std::sqrt(gamma*pL/rhoL);
    double cR = std::sqrt(gamma*pR/rhoR);

    // --------------------------
    // p* を Newton 法で求める
    // --------------------------
    // Two-Acoustic Wave Approximationに基づく初期推定値 (安定性向上)
    double aL = rhoL * cL;
    double aR = rhoR * cR;
    double p_guess = (aL * pR + aR * pL + aL * aR * (uL - uR)) / (aL + aR);

    double p_old = std::max(1e-8, p_guess); // 負圧回避
    const double tol = 1e-6;

    for (int iter = 0; iter < 100; iter++){
        double fL  = f_func(p_old, pL, rhoL, gamma);
        double fR  = f_func(p_old, pR, rhoR, gamma);
        double func = fL + fR + (uL - uR); // F(P) = f_L(P) + f_R(P) + (u_L - u_R)

        if (std::abs(func) < tol) break;

        // derivative df/dp
        double dfL = 0.0;
        double dfR = 0.0;

        // dfL
        if (p_old > pL) {
            // 衝撃波 (Shock) の導関数
            double AK = 2.0 / ((gamma+1.0)*rhoL);
            double BK = (gamma-1.0)/(gamma+1.0) * pL;
            dfL = std::sqrt(AK/(p_old+BK)) *
                  (1.0 - 0.5*(p_old - pL)/(p_old + BK));
        } else {
            // 膨張波 (Rarefaction) の導関数
            dfL = (1.0/(rhoL*cL)) * // cL (ループ外で計算) を使用
                  std::pow(p_old/pL, -(gamma+1.0)/(2.0*gamma));
        }

        // dfR
        if (p_old > pR) {
            // 衝撃波 (Shock) の導関数
            double AK = 2.0 / ((gamma+1.0)*rhoR);
            double BK = (gamma-1.0)/(gamma+1.0) * pR;
            dfR = std::sqrt(AK/(p_old+BK)) *
                  (1.0 - 0.5*(p_old - pR)/(p_old + BK));
        } else {
            // 膨張波 (Rarefaction) の導関数
            dfR = (1.0/(rhoR*cR)) * // cR (ループ外で計算) を使用
                  std::pow(p_old/pR, -(gamma+1.0)/(2.0*gamma));
        }

        double df = dfL + dfR;
        p_old -= func / df;
        if (p_old < 1e-8) p_old = 1e-8; // 負圧回避
    }

    double p_star = p_old;

    // u*
    double u_star = 0.5 * (uL + uR + f_func(p_star,pR,rhoR,gamma)
                                     - f_func(p_star,pL,rhoL,gamma));

    // --------------------------
    // 各 x ごとに exact を決める
    // --------------------------

    for (int i=0;i<N;i++){
        double xi = (X[i] - x0) / t; // 波の速度 S (x/t)

        if (xi <= u_star) {
            // --------------------
            // Left Wave (xi <= u*) : 左側からの波
            // --------------------
            if (p_star > pL) {
                // 左衝撃波 (L-Shock)
                // 衝撃波速度 SL の計算
                double SL_sq = (p_star * (gamma + 1.0) / (2.0 * rhoL) + (gamma - 1.0) * pL / (2.0 * rhoL));
                double SL = uL - std::sqrt(SL_sq); 

                if (xi <= SL) { 
                    // 領域 5: 初期左状態 (L)
                    rho_e[i]=rhoL; u_e[i]=uL; P_e[i]=pL;
                }
                else {        
                    // 領域 3: 左中間状態 (ρ3, u*, p*)
                    rho_e[i]=rhoL * ( (p_star/pL + (gamma-1.0)/(gamma+1.0)) /
                                      ( (gamma-1.0)/(gamma+1.0)*(p_star/pL)+1.0 ) );
                    u_e[i]=u_star; P_e[i]=p_star;
                }
            } else {
                // 左膨張波 (L-Rarefaction)
                double cL_star = cL * std::pow(p_star/pL, (gamma - 1.0) / (2.0 * gamma));
                double head = uL - cL;      // 波頭速度 (SLH)
                double tail = u_star - cL_star; // 波尾速度 (STL)

                if (xi <= head) {
                    // 領域 5: 初期左状態 (L)
                    rho_e[i]=rhoL; u_e[i]=uL; P_e[i]=pL;
                }
                else if (xi <= tail) {
                    // 領域 4: 膨張波内 (RW)
                    // u = (gamma-1)/(gamma+1) * uL + 2/(gamma+1) * (cL + xi)
                    u_e[i] = (gamma - 1.0)/(gamma + 1.0) * uL + (2.0 / (gamma + 1.0)) * (cL + xi);
                    double c_rw = u_e[i] - xi; // c = u - xi
                    
                    // 状態量の計算 (等エントロピー関係)
                    rho_e[i] = rhoL * std::pow(c_rw/cL, 2.0/(gamma-1.0));
                    P_e[i] = pL * std::pow(c_rw/cL, 2.0*gamma/(gamma-1.0));
                }
                else {
                    // 領域 3: 左中間状態 (ρ3, u*, p*)
                    rho_e[i] = rhoL * std::pow(p_star/pL, 1.0/gamma);
                    u_e[i] = u_star;
                    P_e[i] = p_star;
                }
            }
        }
        else {
            // --------------------
            // Right Wave (xi > u*) : 右側からの波
            // --------------------
            if (p_star > pR) {
                // 右衝撃波 (R-Shock)
                // 衝撃波速度 SR の計算
                double SR_sq = (p_star * (gamma + 1.0) / (2.0 * rhoR) + (gamma - 1.0) * pR / (2.0 * rhoR));
                double SR = uR + std::sqrt(SR_sq); 

                if (xi >= SR) { 
                    // 領域 1: 初期右状態 (R)
                    rho_e[i]=rhoR; u_e[i]=uR; P_e[i]=pR;
                }
                else {        
                    // 領域 2: 右中間状態 (ρ2, u*, p*)
                    rho_e[i]=rhoR * ( (p_star/pR + (gamma-1.0)/(gamma+1.0)) /
                                      ( (gamma-1.0)/(gamma+1.0)*(p_star/pR)+1.0 ) );
                    u_e[i]=u_star; P_e[i]=p_star;
                }
            } else {
                // 右膨張波 (R-Rarefaction)
                double cR_star = cR * std::pow(p_star/pR, (gamma - 1.0) / (2.0 * gamma));
                double head = uR + cR;      // 波頭速度 (SRH)
                double tail = u_star + cR_star; // 波尾速度 (STR)

                if (xi >= head) {
                    // 領域 1: 初期右状態 (R)
                    rho_e[i]=rhoR; u_e[i]=uR; P_e[i]=pR;
                }
                else if (xi >= tail) {
                    // 領域 4: 膨張波内 (RW)
                    // 音速 c_rw の計算
                    double c_rw = (2.0/(gamma+1.0))*(cR - 0.5*(gamma-1.0)*(xi-uR));
                    
                    // 速度 u_e[i] の計算: u = xi - c
                    u_e[i] = xi - c_rw; 
                    
                    // 状態量の計算 (等エントロピー関係)
                    rho_e[i] = rhoR * std::pow(c_rw/cR, 2.0/(gamma-1.0));
                    P_e[i] = pR * std::pow(c_rw/cR, 2.0*gamma/(gamma-1.0));
                }
                else {
                    // 領域 2: 右中間状態 (ρ2, u*, p*)
                    rho_e[i] = rhoR * std::pow(p_star/pR, 1.0/gamma);
                    u_e[i] = u_star;
                    P_e[i] = p_star;
                }
            }
        }
    }
}

//時間発展
// WENO_STATE.cpp

void EulerSolver::run(double CFL, double t_end, const string &scheme)
{
    const int ng = 3;
    const int N  = U[0].size();
    const int Nin = N - 2 * ng;

    vector<vector<double> > q  = U;              // 作業用 (RKの基点状態)
    vector<vector<double> > q1 = U, q2 = U;      // RKの中間状態

    double time = 0.0;
    int step = 0;

    const double SMALL_VAL = 1e-8; 

    auto apply_floor = [&](vector<vector<double> >& q_state) {
        for (int i = 0; i < N; ++i) {
            double rho = q_state[0][i];
            double mom = q_state[1][i];
            double E = q_state[2][i];
            
            // 1. 密度フロアのチェック (ロバストな運動量ゼロ化を使用)
            if (rho < SMALL_VAL) {
                q_state[0][i] = SMALL_VAL;
                q_state[1][i] = 0.0; 
                q_state[2][i] = SMALL_VAL / (gamma - 1.0);
            
            } else {
                // 密度が正の場合、圧力のみチェック
                double u = mom / rho;
                double E_kin = 0.5 * rho * u * u; 
                double P = (gamma - 1.0) * (E - E_kin);

                if (P < SMALL_VAL) {
                    q_state[2][i] = SMALL_VAL / (gamma - 1.0) + E_kin; 
                }
            }
        }
    };
    // ------------------------------------------------------------------

    while (time < t_end)
    {
        vector<vector<double> > q_in(3, vector<double>(Nin));
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q_in[k][i] = q[k][i + ng];

        vector<double> ws = euler_wavespeed(q_in);
        double ws_max = max({fabs(ws[0]), fabs(ws[1]), fabs(ws[2])});
        
        // 最大波速のクリッピング (dtの暴落/発散を防ぐ)
        const double MAX_SAFE_WAVESPEED = 1000.0; 
        const double MIN_SAFE_WAVESPEED = 1e-6; 
        ws_max = std::min(ws_max, MAX_SAFE_WAVESPEED); 
        ws_max = std::max(ws_max, MIN_SAFE_WAVESPEED);
        
        double dt_CFL = CFL * dx / ws_max; // CFL制限された安定なdt
        
        double dt_rem = t_end - time;
        double dt_exec = std::min(dt_CFL, dt_rem);

        if (dt_exec < 1e-12) {
             break; 
        }

        // --- 3. RK3ステップを実行 (dt_execを使用) ---

        // RK3-1
        apply_BC(q, leftBC, rightBC);
        auto L0 = compute_RHS(q, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q1[k][i+ng] = q[k][i+ng] + dt_exec * L0[i][k];
        
        apply_floor(q1); 
        apply_BC(q1, leftBC, rightBC); 

        // RK3-2
        apply_BC(q1, leftBC, rightBC);
        auto L1 = compute_RHS(q1, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q2[k][i+ng] = 0.75*q[k][i+ng] + 0.25*(q1[k][i+ng] + dt_exec * L1[i][k]);

        apply_floor(q2); 
        apply_BC(q2, leftBC, rightBC); 

        // RK3-3
        apply_BC(q2, leftBC, rightBC);
        auto L2 = compute_RHS(q2, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q[k][i+ng] = (1.0/3.0)*q[k][i+ng]
                            + (2.0/3.0)*(q2[k][i+ng] + dt_exec * L2[i][k]);

        apply_floor(q);
        apply_BC(q, leftBC, rightBC);

        for(int i=ng; i<N-ng; ++i){
            if (std::isnan(q1[0][i]) || std::isnan(q1[1][i]) || std::isnan(q1[2][i])) {
                cout << "NaN detected at step " << step << ", i=" << i << endl;
                cout << "rho=" << q[0][i] << ", mom=" << q[1][i] << ", E=" << q[2][i] << endl;
                return;
            }
        }


        time += dt_exec;
        step++;

        debug_check_min_state(q, gamma, step, time);

        cout << "Step = " << step
             << ", dt = " << dt_exec
             << ", time = " << time << endl;
    }

    U = q;
    this->final_time = time;
}

void EulerSolver::save_results(const string& filename, const string& type) const{


    const int ng = 3;
    ofstream outfile(filename);

    if (!outfile.is_open()) {
        cerr << "Error: Could not open file " << filename << " for writing.\n";
        return;
    }

    outfile << "X,Density(rho),Velocity(u),Pressure(P)\n";
    vector<double> rho_e, u_e, P_e;
    compute_exact_riemann(type, X_coords, final_time, rho_e, u_e, P_e);

    
    // 物理セル（ngからN-ng-1まで）のみを出力
    for (int i = ng; i < N - ng; ++i) {
        
        // 物理量の計算
        double rho = U[0][i];
        double mom = U[1][i];
        double E   = U[2][i];

        double u = mom / rho;
        double P = (gamma - 1.0) * (E - 0.5 * rho * u * u);
        
        outfile << fixed << setprecision(10) 
                << X_coords[i] << ","
                << rho << ","
                << u << ","
                << P << "\n";
    }

    outfile.close();
    cout << "Final results saved to " << filename << endl;
}


