#include "TVD.h"
#include <array>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
using namespace std;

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

/**
BaseSolver
**/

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

//局所最大波速
vector<double> BaseSolver::euler_wavespeed(const vector<vector<double> >& U){

    int N = U[0].size();
    vector<double> ws(3, 0.0);
    double R = 286.9;
    double rho,u,e,p,T,c;

    vector<double> u_vals(N), c_vals(N);

    for(int i=0;i<N;++i){
        rho = U[0][i];
        u   = U[1][i] / rho;
        e   = U[2][i];
        p   = (gamma - 1.0) * (e - 0.5 * rho * u * u);
        
        // ---- 温度チェック ----
        // T = p / (R * rho);
        // if (T < 0.0 || isnan(T) || isinf(T)) {
        //     cerr << "\n============================================================\n";
        //     cerr << "   Warning: Negative or invalid temperature detected!\n";
        //     cerr << "   Cell index: " << i << "   T = " << T << "\n";
        //     cerr << "   Solution is numerically unstable. Exiting...\n";
        //     cerr << "============================================================\n\n";
        //     exit(EXIT_FAILURE);
        // }
        // ----------------------

        c   = sqrt(fabs(gamma*p/rho));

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



/**
WENO
**/

static inline double minmod(double a, double b){
    if(a * b < 0.0) return 0.0;
    return (fabs(a) < fabs(b)) ? a : b;
};

//f_char_ps:五点のステンシルのフラックスを取り出したもの
double WENO::phi_weno5(const vector<double>& f_char_ps ,const string& adv){

    double f_i_m2,f_i_m1,f_i,f_i_p1,f_i_p2;
    double f0,f1,f2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double flux_pos_half;

    f_i_m2 = f_char_ps[0];
    f_i_m1 = f_char_ps[1];
    f_i    = f_char_ps[2];
    f_i_p1 = f_char_ps[3];
    f_i_p2 = f_char_ps[4];

    f0 = (1.0/3.0)  * f_i_m2 - (7.0/6.0) * f_i_m1 + (11.0/6.0) * f_i;
    f1 = (-1.0/6.0) * f_i_m1 + (5.0/6.0) * f_i    + (1.0/3.0)  * f_i_p1;
    f2 = (1.0/3.0)  * f_i    + (5.0/6.0) * f_i_p1 - (1.0/6.0)  * f_i_p2;

    beta_0 = (13.0/12.0)*(f_i_m2 - 2*f_i_m1 + f_i) * (f_i_m2 - 2*f_i_m1 + f_i) 
                + (1.0/4.0)*(f_i_m2 - 4*f_i_m1 + 3*f_i) * (f_i_m2 - 4*f_i_m1 + 3*f_i);
    beta_1 = (13.0/12.0)*(f_i_m1 - 2*f_i + f_i_p1)*(f_i_m1 - 2*f_i + f_i_p1) 
                + (1.0/4.0)*(f_i_m1 - f_i_p1)*(f_i_m1 - f_i_p1);
    beta_2 = (13.0/12.0)*(f_i - 2*f_i_p1 + f_i_p2)*(f_i - 2*f_i_p1 + f_i_p2)
                + (1.0/4.0)*(3*f_i - 4*f_i_p1 + f_i_p2)*(3*f_i - 4*f_i_p1 + f_i_p2);


    w0_tilde = 0.3/((eps + beta_0)*(eps + beta_0));
    w1_tilde = 0.6/((eps + beta_1)*(eps + beta_1));
    w2_tilde = 0.1/((eps + beta_2)*(eps + beta_2));

    w0 = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w1 = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w2 = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

    if(adv == "LINEAR-FD"){
        w0 = 0.1;
        w1 = 0.6;
        w2 = 0.3;
    }

    flux_pos_half = w0*f0 + w1*f1 + w2*f2;

    return flux_pos_half;
};

double WENO::phi_wenoZ(const vector<double>& f_char_ps, const string& adv){
    double f_i_m2,f_i_m1,f_i,f_i_p1,f_i_p2;
    double f0,f1,f2;
    double beta_0,beta_1,beta_2;
    double w0_tilde, w1_tilde, w2_tilde;
    double w0,w1,w2;
    double flux_pos_half;

    f_i_m2 = f_char_ps[0];
    f_i_m1 = f_char_ps[1];
    f_i    = f_char_ps[2];
    f_i_p1 = f_char_ps[3];
    f_i_p2 = f_char_ps[4];

    f0 = (1.0/3.0)  * f_i_m2 - (7.0/6.0) * f_i_m1 + (11.0/6.0) * f_i;
    f1 = (-1.0/6.0) * f_i_m1 + (5.0/6.0) * f_i    + (1.0/3.0)  * f_i_p1;
    f2 = (1.0/3.0)  * f_i    + (5.0/6.0) * f_i_p1 - (1.0/6.0)  * f_i_p2;
    
    beta_0 = (13.0/12.0)*(f_i_m2 - 2*f_i_m1 + f_i) * (f_i_m2 - 2*f_i_m1 + f_i) 
                + (1.0/4.0)*(f_i_m2 - 4*f_i_m1 + 3*f_i) * (f_i_m2 - 4*f_i_m1 + 3*f_i);
    beta_1 = (13.0/12.0)*(f_i_m1 - 2*f_i + f_i_p1)*(f_i_m1 - 2*f_i + f_i_p1) 
                + (1.0/4.0)*(f_i_m1 - f_i_p1)*(f_i_m1 - f_i_p1);
    beta_2 = (13.0/12.0)*(f_i - 2*f_i_p1 + f_i_p2)*(f_i - 2*f_i_p1 + f_i_p2)
                + (1.0/4.0)*(3*f_i - 4*f_i_p1 + f_i_p2)*(3*f_i - 4*f_i_p1 + f_i_p2);

    double epsilon = 1e-40;
    double tau = fabs(beta_0 - beta_2);

    w0_tilde = 0.3 * (1 + (tau / (beta_0 + epsilon)) * (tau / (beta_0 + epsilon)));
    w1_tilde = 0.6 * (1 + (tau / (beta_1 + epsilon)) * (tau / (beta_1 + epsilon)));
    w2_tilde = 0.1 * (1 + (tau / (beta_2 + epsilon)) * (tau / (beta_2 + epsilon)));

    w0 = w0_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w1 = w1_tilde/(w0_tilde + w1_tilde + w2_tilde);
    w2 = w2_tilde/(w0_tilde + w1_tilde + w2_tilde);

    if (adv == "LINEAR-FD"){
        w0 = 0.1;
        w1 = 0.6;
        w2 = 0.3;
    }

    flux_pos_half = w0*f0 + w1*f1 + w2*f2;

    return flux_pos_half;
};

double WENO::phi_TVD(const vector<double>& f_char_ps, const vector<double>& q_char_ps){

    double f_i_m2,f_i_m1,f_i,f_i_p1,f_i_p2;
    double f0,f1,f2;
    double flux_low, flux_high;
    double Phi_r;
    double flux_pos_half;

    //F_low
    flux_low = f_char_ps[2];

    //F_high
    f_i_m2 = f_char_ps[0];
    f_i_m1 = f_char_ps[1];
    f_i    = f_char_ps[2];
    f_i_p1 = f_char_ps[3];
    f_i_p2 = f_char_ps[4];

    f0 = (1.0/3.0)  * f_i_m2 - (7.0/6.0) * f_i_m1 + (11.0/6.0) * f_i;
    f1 = (-1.0/6.0) * f_i_m1 + (5.0/6.0) * f_i    + (1.0/3.0)  * f_i_p1;
    f2 = (1.0/3.0)  * f_i    + (5.0/6.0) * f_i_p1 - (1.0/6.0)  * f_i_p2;

    flux_high = 0.1*f0 + 0.6*f1 + 0.3*f2;

    // --- 3. 勾配比 r の計算 ---
    const double TOL = 1e-12;
    double r;
    double q_i_m2,q_i_m1,q_i,q_i_p1,q_i_p2;

    q_i_m2 = q_char_ps[0];
    q_i_m1 = q_char_ps[1];
    q_i    = q_char_ps[2];
    q_i_p1 = q_char_ps[3];
    q_i_p2 = q_char_ps[4];

    // r = (q_{i+1} - q_i) / (q_i - q_{i-1})
    double du_down = q_i - q_i_m1;         
    double du_up   = q_i_p1 - q_i;         
    r = (fabs(du_down) > TOL) ? (du_up / du_down) : 0.0;

    // --- 4. TVDリミッター Φ(r) の適用 ---
    Phi_r = minmod(1.0, r);
    // --- 5. 最終流束の計算 (F = F_low + Phi(r) * (F_high - F_low)) ---
    flux_pos_half = flux_low + Phi_r * (flux_high - flux_low);

    return flux_pos_half;
};

double WENO::phi_TVD_MUSCL(const vector<double>& f_char_ps, const vector<double>& q_char_ps){

    double flux_low, flux_high;
    double r;
    double Phi_r;
    double flux_pos_half;
    const double TOL = 1e-12;

    double f_im1 = f_char_ps[1];
    double f_i   = f_char_ps[2];
    double f_ip1 = f_char_ps[3];

    double q_im1 = q_char_ps[1];
    double q_i   = q_char_ps[2];
    double q_ip1 = q_char_ps[3];

    flux_low = f_i;

    double dq_down = q_i - q_im1; 
    double dq_up   = q_ip1 - q_i;
    r = (fabs(dq_down) > TOL) ? (dq_up / dq_down) : 0.0;
    Phi_r = minmod(1.0, r);

    flux_pos_half = f_i + 0.5 * Phi_r * (f_i - f_im1);

    return flux_pos_half; 

};
/**
EulerSolver
**/

EulerSolver::EulerSolver(int N_, double gamma_, const string &left, const string &right)
    : BaseSolver(gamma_), WENO(), N(N_), dx(0.0), leftBC(left), rightBC(right) {}


// 内部ユーティリティ
// q: conservative variables, f: fluxes, q_st: representative state (cell-averaged)
void EulerSolver::proj_to_char(
    const vector<vector<double> >& q, //6*3
    const vector<vector<double> >& f, //6*3
    const vector<double> & q_st, 
    vector<vector<double> >& q_char, 
    vector<vector<double> >& f_char){

    double rho, u, e, p, c;
    vector<vector<double> > L(3,vector<double>(3,0.0));

    rho = q_st[0];
    u   = q_st[1] / rho;
    e   = q_st[2];
    p   = (gamma - 1.0) * (e - 0.5 * rho * u * u);
    c   = sqrt(gamma * p / rho);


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
    f_char.assign(ns, vector<double>(3, 0.0));
    
    //５点をそれぞれ変換i = [0,1,2,3,4]
    for (int i = 0; i < ns; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                q_char[i][j] += L[j][k] * q[i][k];
                f_char[i][j] += L[j][k] * f[i][k];
            }
        }
    }
};

// adv: flow direction ("positive" or "negative")
vector<vector<double> > EulerSolver::compute_Char_Flux(
    const vector<vector<double> >& q, 
    const string& adv, 
    const string& scheme
){
    const int stencilSize = 5;
    const int ng = 3;
    const int N = q[0].size();
    const int N_half = N - 2*ng + 1;
    const int N_var = 3;

    //全領域のFlux
    auto F = phys_flux(q);

    //i+1/2　のセル平均値
    vector<vector<double> > q_half(N_var, vector<double>(N_half,0.0));
    for(int j=0;j<N_var;++j){
        for(int i=0;i<N_half;++i){
            q_half[j][i] = 0.5 * (q[j][i+ng-1] + q[j][i+ng]);
        }
    }

    vector<vector<double> > q_in(3, vector<double>(N - 2*ng));
    for (int j = 0; j < 3; ++j)
        for (int i = 0; i < N - 2*ng; ++i)
            q_in[j][i] = q[j][i + ng];

    auto wavespeed = euler_wavespeed(q_in);

    vector<vector<double> > flux_half(N_half, vector<double>(N_var,0.0));

    for(int i=0;i<N_half;++i){   
        vector<vector<double> > q_stencil, f_stencil;
        take_col_stencil(q, i, stencilSize + 1, q_stencil);
        take_col_stencil(F, i, stencilSize + 1, f_stencil);

        vector<vector<double> > q_char, f_char;
        vector<double> q_mid(3);
        q_mid[0] = q_half[0][i];
        q_mid[1] = q_half[1][i];
        q_mid[2] = q_half[2][i];
        proj_to_char(q_stencil, f_stencil, q_mid, q_char, f_char);

        //WENOの再構築の際に取り出しやすくするために、N_var * 5 に設定
        vector<vector<double> > flux_plus(N_var, vector<double>(stencilSize,0.0));
        vector<vector<double> > flux_minus(N_var, vector<double>(stencilSize,0.0));
        vector<vector<double> > q_plus(N_var, vector<double>(stencilSize,0.0));
        vector<vector<double> > q_minus(N_var, vector<double>(stencilSize,0.0));

        //q_char, f_char は6*3で返ってくることに注意
        /**
          1 2 3 
        1
        2
        3
        4
        5
        6
        **/

        /**
        flux_plus, flux_minus

          1 2 3 4 5 6
        1
        2
        3 

        **/
        for(int j=0;j<stencilSize;++j){
            for(int k=0;k<N_var;++k){
                flux_plus[k][j]  = 0.5 * (f_char[j][k] + wavespeed[k] * q_char[j][k]);
                flux_minus[k][j] = 0.5 * (f_char[j+1][k] - wavespeed[k] * q_char[j+1][k]);
            }
        }

        for(int j=0;j<stencilSize;j++){
            for(int k=0;k<N_var;k++){
                q_plus[k][j]  = q_char[j][k];
                q_minus[k][j] = q_char[j+1][k];
            }
        }

        //flux_half : N_half*3
        //変数ごとにWENOに渡す
        for (int k = 0; k < N_var; ++k) {
            if (scheme == "WENO-JS") {

                flux_half[i][k] = phi_weno5(vector<double>(flux_plus[k]), adv)
                                + phi_weno5(vector<double>(flux_minus[k].rbegin(), flux_minus[k].rend()), adv);

            } else if (scheme == "WENO-Z") {

                flux_half[i][k] = phi_wenoZ(flux_plus[k], adv)
                                + phi_wenoZ(vector<double>(flux_minus[k].rbegin(), flux_minus[k].rend()), adv);

            } else if(scheme == "TVD") {

                flux_half[i][k] = phi_TVD(vector<double>(flux_plus[k]), vector<double>(q_plus[k]))
                                + phi_TVD(vector<double>(flux_minus[k].rbegin(), flux_minus[k].rend()), vector<double>(q_minus[k].rbegin(), q_minus[k].rend()));

            } else if(scheme == "TVD3") {

                flux_half[i][k] = phi_TVD_MUSCL(vector<double>(flux_plus[k]), vector<double>(q_plus[k]))
                                + phi_TVD_MUSCL(vector<double>(flux_minus[k].rbegin(), flux_minus[k].rend()), vector<double>(q_minus[k].rbegin(), q_minus[k].rend()));

            }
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



    // vector<double> X(N, 0.0);
    // this -> dx = (X_max - X_min) / (N - 2*ng - 1);

    // for (int i = ng; i < N - ng; ++i) X[i] = X_min + (i - ng) * this -> dx;

    double dx_ghost = X[4] - X[3];

    for(int i=0;i<ng;++i){
        X[i] = X_min + (i - 3) * dx_ghost;
        X[N-(i+1)] = X_max + (3 - i) * dx_ghost;
    }

    

    vector<double> rho(N, 0.0), u(N, 0.0), P(N, 0.0), T(N, 0.0);
    
    if(type == "Sod"){

        rho1 = 0.125; u1 = 0; p1 = 0.1;
        rho4 = 1.0;   u4 = 0; p4 = 1;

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
    const string &adv, 
    const string &left_bc, 
    const string &right_bc, 
    const string &scheme
){
    const int ng    = 3;
    const int N     = q[0].size();
    const int Nin   = N - 2*ng;        // 物理セル数 (例: 494)
    const int N_half = Nin + 1;         // 物理界面数 (例: 495)　境界条件は別で設定　ノイマン条件の時は初期値で０を代入　壁条件の時は、i_start i_end　を拡張
    const int N_var = 3;

    auto f_char = compute_Char_Flux(q, adv, scheme);

    vector<vector<double> > q_half(N_var, vector<double>(N_half,0.0));
    for(int j=0;j<N_var;++j){
        for(int i=0;i<N_half;++i){
            q_half[j][i] = 0.5 * (q[j][i+ng-1] + q[j][i+ng]);
        }
    }

    vector<array<array<double,3>,3> > R_mat(N_half);

    for(int i=0;i<N_half;++i){

        double rho = q_half[0][i];
        double u   = q_half[1][i] / rho;
        double e   = q_half[2][i];
        double p   = (gamma - 1.0) * (e - 0.5 * rho * u * u);
        double c   = sqrt(gamma * p / rho);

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
        // ★ 修正3: インデックスを Nin-1 (493) に修正
        for (int k = 0; k < N_var; ++k) rhs[Nin - 1][k] = Rdot[k]; 
    }

    int i_start = 1;           // 物理セル index（0..Nin-1）。Wall/Force-Freeは1から
    int i_end   = Nin - 1;     // Wall/Force-FreeはNin-2までループ (i < Nin-1)

    // Neumann境界の処理
    if (left_bc  == "Neumann") i_start -= 1; // i_start=0
    if (right_bc == "Neumann") i_end   += 1; // i_end=Nin (i < Nin)

    for (int i = i_start; i < i_end; ++i){
        for (int k = 0; k < N_var; ++k){
            double Rp = 0.0, Rm = 0.0;
            for(int j=0; j<N_var;++j){
                Rp += R_mat[i+1][k][j]   * f_char[i+1][j];     // (i+1/2)
                Rm += R_mat[i][k][j]     * f_char[i][j];       // (i-1/2)
            }
            rhs[i][k] = -(Rp - Rm) / dx;    
        }
    }

    return rhs;
};

//時間発展
void EulerSolver::run(double CFL, double t_end)
{
    const int ng = 3;
    const int N  = U[0].size();
    const int Nin = N - 2 * ng;

    vector<vector<double> > q   = U;              // 作業用
    vector<vector<double> > q1  = U, q2 = U;

    double time = 0.0;
    int step = 0;

    while (time < t_end)
    {
        // --- 1) 最大波速から dt ---
        vector<vector<double> > q_in(3, vector<double>(Nin));
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q_in[k][i] = q[k][i + ng];


        vector<double> ws = euler_wavespeed(q_in);
        double ws_max = max({fabs(ws[0]), fabs(ws[1]), fabs(ws[2])});
        double dt = CFL * dx / ws_max;

        // --- 2) RK3-1 ---
        apply_BC(q, leftBC, rightBC);
        auto L0 = compute_RHS(q, dx, "WENO", leftBC, rightBC, "TVD3"); //WENO-JS WENO-Z
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q1[k][i+ng] = q[k][i+ng] + dt * L0[i][k];

        // --- 3) RK3-2 ---
        apply_BC(q1, leftBC, rightBC);
        auto L1 = compute_RHS(q1, dx, "WENO", leftBC, rightBC, "TVD3"); //WENO-JS WENO-Z
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q2[k][i+ng] = 0.75*q[k][i+ng] + 0.25*(q1[k][i+ng] + dt * L1[i][k]);

        // --- 4) RK3-3 ---
        apply_BC(q2, leftBC, rightBC);
        auto L2 = compute_RHS(q2, dx, "WENO", leftBC, rightBC, "TVD3"); //WENO-JS WENO-Z
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q[k][i+ng] = (1.0/3.0)*q[k][i+ng]
                            + (2.0/3.0)*(q2[k][i+ng] + dt * L2[i][k]);

        //blast Waveでの負の温度を避けるための下限値設定
        
        const double SMALL_VAL = 1e-12;
        for (int i = 0; i < N; ++i) {
            double rho = q[0][i];
            double mom = q[1][i];
            double E = q[2][i];

            // 1. 密度フロアのチェック
            if (rho < SMALL_VAL) {
                // ローカル変数と配列を全て更新
                rho = SMALL_VAL;
                q[0][i] = rho;
                
                mom = 0.0; //ローカル変数 mom を更新 (重要)
                q[1][i] = mom;

                E = SMALL_VAL / (gamma - 1.0);
                q[2][i] = E;
            } 

            // 2. 圧力フロアのチェック
            double u = mom / rho;
            double E_kin = 0.5 * rho * u * u;
            double P = (gamma - 1.0) * (E - E_kin);

            if (P < SMALL_VAL) {
                P = SMALL_VAL;
                q[2][i] = P / (gamma - 1.0) + E_kin; 
            }
        }

        // 時間更新
        time += dt;
        step++;

        cout << "Step = " << step
             << ", dt = " << dt
             << ", time = " << time << endl;
    }

    // 最終解をメンバに保存
    U = q;
}

void EulerSolver::save_results(const string& filename) const{

    const int ng = 3;
    ofstream outfile(filename);

    if (!outfile.is_open()) {
        cerr << "Error: Could not open file " << filename << " for writing.\n";
        return;
    }

    // ヘッダ行
    outfile << "X,Density(rho),Velocity(u),Pressure(P)\n";
    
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