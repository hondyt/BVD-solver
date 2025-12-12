#include "BVD.h"
#include <array>
#include <algorithm>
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
    // ---- 最終チェック（ここを追加） ----
    double rho_new = q_face[0];
    double mom_new = q_face[1];
    double E_new   = q_face[2];

    if (rho_new <= rho_min) {
        q_face = q_cell;     // 完全にセル平均に戻す
        return;
    }

    double u_new = mom_new / rho_new;
    double p_new = (gamma - 1.0) * (E_new - 0.5 * rho_new * u_new * u_new);

    if (!isfinite(p_new) || p_new <= p_min) {
        q_face = q_cell;     // これもダメならセル平均に戻す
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

//================//
//-----SCHEME-----//
//================//

//f_char_ps:五点のステンシルのフラックスを取り出したもの
double SCHEME::phi_wenoJS(const vector<double>& q_char_ps){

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

double SCHEME::phi_wenoZ(const vector<double>& q_char_ps){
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

// THINC_STATE.cpp 内

THINC_face SCHEME::phi_thinc(const vector<double>& q_char_ps)
{
    const double eps_thinc = 1e-20;
    //const double beta      = 2.045;

    // 安全チェック
    if (q_char_ps.size() < 5) {
        THINC_face out;
        double qi = q_char_ps.empty() ? 0.0 : q_char_ps[0];
        out.UL = qi;
        out.UR = qi;
        return out;
    }

    double q_im = q_char_ps[1];  // q_{i-1}
    double q_i  = q_char_ps[2];  // q_i
    double q_ip = q_char_ps[3];  // q_{i+1}

    // --- adaptive beta 計算 ---
    double grad = fabs(q_ip - q_im);
    double base = fabs(q_i) + 1e-12;  

    double beta = 1.6 + 0.5 * (grad / base);

    // クリップ（暴走を防ぐ）
    if (beta < 1.2) beta = 1.2;
    if (beta > 3.5) beta = 3.5;

    // --- 単調性チェック：極値なら THINC を使わず中心値をそのまま ---
    if ((q_im - q_i) * (q_i - q_ip) <= 0.0) {
        THINC_face out;
        out.UL = q_i;
        out.UR = q_i;
        return out;
    }

    // --- min/max スケーリング ---
    double U_min = min(q_im, q_ip);
    double U_max = max(q_im, q_ip) - U_min;

    if (fabs(U_max) < eps_thinc) {
        // ほぼ一定 → そのまま
        THINC_face out;
        out.UL = q_i;
        out.UR = q_i;
        return out;
    }

    // 勾配の向き
    double gamma_thinc = (q_ip > q_im) ? 1.0 : -1.0;

    double tanh_beta = tanh(beta);

    double A = (1.0 / tanh(beta)) * ((1.0/cosh(beta)) - 1.0);

    // 左界面 i+1/2 の左極限 UL
    double UL = U_min + 0.5 * U_max *
        (1.0 + gamma_thinc * (tanh_beta + A) / (1.0 + A * tanh_beta));

    // 右界面 i-1/2 の右極限 UR
    double UR = U_min + 0.5 * U_max * (1.0 + gamma_thinc * A);

    THINC_face out;
    out.UL = UL;
    out.UR = UR;
    return out;
}




//=====================//
//----EulerSolver------//
//=====================//

EulerSolver::EulerSolver(int N_, double gamma_, const string &left, const string &right)
    : BaseSolver(gamma_), SCHEME(), N(N_), dx(0.0), leftBC(left), rightBC(right) {}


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



FaceState EulerSolver::reconstruct_WENO(
    const vector<vector<double> >& q, 
    const string& scheme
){
    const int stencilSize = 5;
    const int ng = 3;
    const int N = q[0].size();
    const int N_half = N - 2*ng + 1;
    const int N_var = 3;
    vector<vector<double> > UL(N_var, vector<double>(N_half,0.0));
    vector<vector<double> > UR(N_var, vector<double>(N_half,0.0));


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

        if (c < MIN_SOUND_SPEED) {
        c = MIN_SOUND_SPEED;
        }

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

        auto reconstruct = [&](const vector<double>& stencil)->double{
            if(scheme == "WENO-JS"){
                return phi_wenoJS(stencil);
            } else if (scheme == "WENO-Z") {
                return phi_wenoZ(stencil);
            // } else if (scheme == "WENO-Zplus") {
            //     return phi_wenoZplus(stencil);
            // } else if (scheme == "WENO-M") {
            //     return phi_wenoM(stencil);
            // } else if (scheme == "WENO-AO"){
            //     return phi_wenoAO(stencil);
            } else{
                return phi_wenoJS(stencil);
            }
        };
        
        //flux_half : N_half*3
        for(int m=0; m<N_var; ++m){
            qL[m] = reconstruct(vector<double>(q_plus[m]));
            qR[m] = reconstruct(vector<double>(q_minus[m].rbegin(), q_minus[m].rend()));
        }

        //特性変換
        for(int l=0;l<N_var;++l){
            UL[l][i] = R_mat[i][l][0]*qL[0] + R_mat[i][l][1]*qL[1] + R_mat[i][l][2]*qL[2];
            UR[l][i] = R_mat[i][l][0]*qR[0] + R_mat[i][l][1]*qR[1] + R_mat[i][l][2]*qR[2];
        }
    } 

    FaceState out;
    out.U_Left = UL;
    out.U_Right = UR;

    return out;
};

// THINC_STATE.cpp 内

FaceState EulerSolver::reconstruct_THINC(
    const vector<vector<double> >& q)
{
    const int stencilSize = 5;
    const int ng = 3;
    const int N  = q[0].size();
    const int N_var = 3;
    const int N_half = N - 2*ng + 1;  // i+1/2 の数
    vector<vector<double> > UL(N_var, vector<double>(N_half,0.0));
    vector<vector<double> > UR(N_var, vector<double>(N_half,0.0));

    // i+1/2 のセル平均値（Roe 行列計算用）
    vector<vector<double> > q_half(N_var, vector<double>(N_half, 0.0));
    for (int j = 0; j < N_var; ++j) {
        for (int i = 0; i < N_half; ++i) {
            q_half[j][i] = 0.5 * (q[j][i + ng - 1] + q[j][i + ng]);
        }
    }

    const double CHAR_SMALL_VAL   = 1e-8;
    const double MIN_SOUND_SPEED  = 1e-5;

    // 右固有ベクトル行列 R_mat[i] (3x3)
    vector<array<array<double,3>,3> > R_mat(N_half);
    for (int i = 0; i < N_half; ++i) {

        double rho = q_half[0][i];
        double mom = q_half[1][i];
        double E   = q_half[2][i];

        if (rho < CHAR_SMALL_VAL) rho = CHAR_SMALL_VAL;
        double u = mom / rho;

        double E_kin = 0.5 * rho * u * u;
        double p = (gamma - 1.0) * (E - E_kin);
        if (p < CHAR_SMALL_VAL) p = CHAR_SMALL_VAL;

        double c = sqrt(gamma * p / rho);
        if (c < MIN_SOUND_SPEED) c = MIN_SOUND_SPEED;

        auto &R = R_mat[i];
        // 1D Euler の右固有ベクトル
        R[0][0] = 1.0;
        R[0][1] = 1.0;
        R[0][2] = 1.0;

        R[1][0] = u - c;
        R[1][1] = u;
        R[1][2] = u + c;

        R[2][0] = c * c / (gamma - 1.0) + 0.5 * u * u - u * c;
        R[2][1] = 0.5 * u * u;
        R[2][2] = c * c / (gamma - 1.0) + 0.5 * u * u + u * c;
    }

    for (int i = 0; i < N_half; ++i) {

        int i_cell_L = i + ng - 1;
        int i_cell_R = i + ng;

        // =======================
        // 左セル側の特性値ステンシル
        // =======================
        vector<vector<double> > stencil_L;
        take_col_stencil(q, i_cell_L - 2, stencilSize, stencil_L);
        // stencil_L: 5×3 ≈ [iL-2, iL-1, iL, iL+1, iL+2]

        vector<vector<double> > q_char_L;
        vector<double> q_st_L(3);
        q_st_L[0] = q[0][i_cell_L];
        q_st_L[1] = q[1][i_cell_L];
        q_st_L[2] = q[2][i_cell_L];
        proj_to_char(stencil_L, q_st_L, q_char_L); // 5×3

        // =======================
        // 右セル側の特性値ステンシル
        // =======================
        vector<vector<double> > stencil_R;
        take_col_stencil(q, i_cell_R - 2, stencilSize, stencil_R);

        vector<vector<double> > q_char_R;
        vector<double> q_st_R(3);
        q_st_R[0] = q[0][i_cell_R];
        q_st_R[1] = q[1][i_cell_R];
        q_st_R[2] = q[2][i_cell_R];
        proj_to_char(stencil_R, q_st_R, q_char_R); // 5×3

        // 転置して [変数][ステンシル] 形式へ
        vector<vector<double> > q_left (N_var, vector<double>(stencilSize, 0.0));
        vector<vector<double> > q_right(N_var, vector<double>(stencilSize, 0.0));
        for (int j = 0; j < stencilSize; ++j) {
            for (int k = 0; k < N_var; ++k) {
                q_left[k][j]  = q_char_L[j][k];
                q_right[k][j] = q_char_R[j][k];
            }
        }

        // =======================
        // THINC による再構築（特性空間）
        // =======================
        vector<double> qL_char(N_var, 0.0);
        vector<double> qR_char(N_var, 0.0);

        for (int m = 0; m < N_var; ++m) {
            THINC_face face_L = phi_thinc(q_left[m]);   // セル iL から UL(i+1/2)
            THINC_face face_R = phi_thinc(q_right[m]);  // セル iR から UR(i+1/2)

            qL_char[m] = face_L.UL;   // 左状態（特性空間）
            qR_char[m] = face_R.UR;   // 右状態（特性空間）
        }

        // 特性 → 物理空間
        for (int l = 0; l < N_var; ++l) {
            UL[l][i] = R_mat[i][l][0]*qL_char[0]+ R_mat[i][l][1]*qL_char[1]+ R_mat[i][l][2]*qL_char[2];

            UR[l][i] = R_mat[i][l][0]*qR_char[0]+ R_mat[i][l][1]*qR_char[1]+ R_mat[i][l][2]*qR_char[2];
        }

    }

    FaceState out;
    out.U_Left = UL;
    out.U_Right = UR;

    return out;
}


vector<vector<double> > EulerSolver::compute_Flux(
    const vector<vector<double> >& q,
    const vector<vector<double> > UL,
    const vector<vector<double> > UR
){
    const int ng = 3;
    const int N  = q[0].size();
    const int N_var = 3;
    const int N_half = N - 2*ng + 1;
    vector<vector<double> > flux_half(N_half, vector<double>(N_var,0.0));

    const double CHAR_SMALL_VAL   = 1e-8;

    for(int i=0;i<N_half;++i){
        // ======================================
        //          positivity limiter
        // ======================================

        int iL = i + ng - 1;
        int iR = i + ng;

        vector<double> ul = {UL[0][i], UL[1][i], UL[2][i]};
        vector<double> ur = {UR[0][i], UR[1][i], UR[2][i]};
        vector<double> q_cell_L = { q[0][iL], q[1][iL], q[2][iL] };
        vector<double> q_cell_R = { q[0][iR], q[1][iR], q[2][iR] };

        positivity_limiter_face(ul, q_cell_L, gamma);
        positivity_limiter_face(ur, q_cell_R, gamma);

        //flux計算
        // UL, UR から波速を計算

        double rhoL = ul[0];
        double rhoR = ur[0];

        if (rhoL < CHAR_SMALL_VAL) rhoL = CHAR_SMALL_VAL;
        if (rhoR < CHAR_SMALL_VAL) rhoR = CHAR_SMALL_VAL;

        double uL   = ul[1] / rhoL;
        double uR   = ur[1] / rhoR;

        double E_kinL = 0.5*rhoL*uL*uL;
        double E_kinR = 0.5*rhoR*uR*uR;
        
        double pL   = (gamma - 1.0) * (ul[2] - E_kinL);
        double pR   = (gamma - 1.0) * (ur[2] - E_kinR);

        if (pL < CHAR_SMALL_VAL) pL = CHAR_SMALL_VAL;
        if (pR < CHAR_SMALL_VAL) pR = CHAR_SMALL_VAL;

        double cL   = sqrt(gamma * pL / rhoL);
        double cR   = sqrt(gamma * pR / rhoR);

        //==============
        //Lax-Friedrichs
        //==============

        double s = max( fabs(uL)+cL, fabs(uR)+cR );
        s = max(s, CHAR_SMALL_VAL);

        vector<double> fL = flux_cal(ul);
        vector<double> fR = flux_cal(ur);

        for(int k=0; k<N_var; ++k){
            flux_half[i][k] = 0.5 * (fL[k] + fR[k] - s * (ur[k] - ul[k]));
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

        rho1 = 1.0;     u1 = 0; p1 = 1;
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

vector<vector<double> > EulerSolver::compute_RHS_BVD(
    const vector<vector<double> >& q,
    double dx,
    const string &left_bc,
    const string &right_bc,
    const string &scheme
){
    const int ng = 3;
    const int N = q[0].size();
    const int Nin = N - 2*ng;
    const int N_half = Nin + 1;
    const int N_var = 3;    

    vector<vector<double> > UL(N_var, vector<double>(N_half));
    vector<vector<double> > UR(N_var, vector<double>(N_half));

    FaceState face_W = reconstruct_WENO(q, scheme);
    FaceState face_T = reconstruct_THINC(q);

    for (int i = 0; i < N_half; ++i) {

        bool thinc_allowed = true;
        bool use_THINC     = false;

        int iL = i + ng - 1;
        int iR = i + ng;

        double rhoL = q[0][iL];
        double momL = q[1][iL];
        double EL   = q[2][iL];

        double rhoR = q[0][iR];
        double momR = q[1][iR];
        double ER   = q[2][iR];

        const double RHO_MIN_THINC = 1e-6;
        const double P_MIN_THINC   = 1e-6;

        // ---- (A) density check ----
        if (rhoL < RHO_MIN_THINC || rhoR < RHO_MIN_THINC) thinc_allowed = false;

        double uL = momL / rhoL;
        double uR = momR / rhoR;

        double pL = (gamma - 1.0) * (EL - 0.5 * rhoL * uL * uL);
        double pR = (gamma - 1.0) * (ER - 0.5 * rhoR * uR * uR);

        // ---- (B) pressure positivity ----
        if (pL < P_MIN_THINC || pR < P_MIN_THINC) thinc_allowed = false;

        if (thinc_allowed) {
            // ---- 圧力比・密度比 ----
            double pratio  = max(pL,pR)  /
                             max(P_MIN_THINC, min(pL,pR));
            double rhoratio = max(rhoL,rhoR) /
                              max(RHO_MIN_THINC, min(rhoL,rhoR));

            // ---- 衝撃波検出：速度差 > 平均音速 ----
            double cL = sqrt(gamma * pL / rhoL);
            double cR = sqrt(gamma * pR / rhoR);
            double c_avg = 0.5*(cL + cR);
            double u_diff = fabs(uL - uR);

            if (pratio > 2.0 || rhoratio > 2.0 || u_diff > c_avg) {
                thinc_allowed = false;  // ← ★ 衝撃波は THINC 禁止
            }
        }

        // ---- (C) BVD 判定（全成分で比較）----
        if (thinc_allowed) {
            use_THINC = BVD_prefer_THINC(
                {face_W.U_Left[0][i],  face_W.U_Left[1][i],  face_W.U_Left[2][i]},
                {face_W.U_Right[0][i], face_W.U_Right[1][i], face_W.U_Right[2][i]},
                {face_T.U_Left[0][i],  face_T.U_Left[1][i],  face_T.U_Left[2][i]},
                {face_T.U_Right[0][i], face_T.U_Right[1][i], face_T.U_Right[2][i]}
            );
        } else {
            use_THINC = false;
        }

        cnt_total_all++;
        if (use_THINC) cnt_THINC_all++;

        // ---- (D) 界面値決定 ----
        for (int m = 0; m < N_var; ++m) {
            if (use_THINC) {
                UL[m][i] = face_T.U_Left[m][i];
                UR[m][i] = face_T.U_Right[m][i];
            } else {
                UL[m][i] = face_W.U_Left[m][i];
                UR[m][i] = face_W.U_Right[m][i];
            }
        }
    }

    //===================
    // --compute flux---
    //===================

    auto f_state = compute_Flux(q, UL, UR);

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
}

// vector<vector<double> > EulerSolver::compute_RHS_BVD(
//         const vector<vector<double> >& q,
//         double dx, 
//         const string &left_bc, 
//         const string &right_bc, 
//         const string &scheme
// ){
//     const int ng    = 3;
//     const int N     = q[0].size();
//     const int Nin   = N - 2*ng;        // 物理セル数 (例: 494)
//     const int N_half = Nin + 1;         // 物理界面数 (例: 495)　境界条件は別で設定　ノイマン条件の時は初期値で０を代入　壁条件の時は、i_start i_end　を拡張
//     const int N_var = 3;

    

//     //=========
//     //---BVD---
//     //=========
//     vector<vector<double> > UL(N_var, vector<double>(N_half));
//     vector<vector<double> > UR(N_var, vector<double>(N_half));

//     FaceState face_W = reconstruct_WENO(q, scheme);
//     FaceState face_T = reconstruct_THINC(q);
    
//     for (int i = 0; i < N_half; ++i) {

//         bool thinc_allowed = true;   // ← THINC を使う資格があるか？
//         bool use_THINC = false;      // ← 最終結果（BVD が決める）

//         // 物理セルインデックス
//         int iL = i + ng - 1;
//         int iR = i + ng;

//         // 左右セルの保存量
//         double rhoL = q[0][iL];
//         double momL = q[1][iL];
//         double EL   = q[2][iL];

//         double rhoR = q[0][iR];
//         double momR = q[1][iR];
//         double ER   = q[2][iR];

//         // 最低許容値
//         const double RHO_MIN_THINC = 1e-6;
//         const double P_MIN_THINC   = 1e-6;

//         // ---- (1) 密度チェック ----
//         if (rhoL < RHO_MIN_THINC || rhoR < RHO_MIN_THINC) {
//             thinc_allowed = false;
//         }

//         // ---- (2) 圧力チェック ----
//         if (thinc_allowed) {
//             double uL = momL / rhoL;
//             double uR = momR / rhoR;

//             double pL = (gamma - 1.0) * (EL - 0.5 * rhoL * uL * uL);
//             double pR = (gamma - 1.0) * (ER - 0.5 * rhoR * uR * uR);

//             if (pL < P_MIN_THINC || pR < P_MIN_THINC) {
//                 thinc_allowed = false;
//             } else {
//                 // 圧力比チェック
//                 double pratio = std::max(pL, pR) /
//                                 std::max(P_MIN_THINC, std::min(pL, pR));
//                 if (pratio > 5.0) {
//                     thinc_allowed = false;
//                 }
//             }
//         }

//         // ---- (3) BVD 判定 ----
//         if (thinc_allowed) {
//             use_THINC = BVD_prefer_THINC(
//                 {face_W.U_Left[0][i], face_W.U_Left[1][i], face_W.U_Left[2][i]},
//                 {face_W.U_Right[0][i], face_W.U_Right[1][i], face_W.U_Right[2][i]},
//                 {face_T.U_Left[0][i], face_T.U_Left[1][i], face_T.U_Left[2][i]},
//                 {face_T.U_Right[0][i], face_T.U_Right[1][i], face_T.U_Right[2][i]}
//             );
//         } else {
//             use_THINC = false; // 明示的に WENO
//         }

//         // ---- (4) 界面値の決定 ----
//         for (int j = 0; j < N_var; ++j) {
//             if (use_THINC) {
//                 UL[j][i] = face_T.U_Left[j][i];
//                 UR[j][i] = face_T.U_Right[j][i];
//             } else {
//                 UL[j][i] = face_W.U_Left[j][i];
//                 UR[j][i] = face_W.U_Right[j][i];
//             }
//         }
//     }


//     //===================
//     // --compute flux---
//     //===================

//     auto f_state = compute_Flux(q, UL, UR);

//     //rhsのサイズをNin(494)
//     //界面値の傾きを取るため物理セル数に一致
//     vector<vector<double> > rhs(Nin, vector<double>(N_var,0.0));

    
//     // 4a) 左端の特性境界（q_cons[3:8] → 5点）
//     {
//         vector<vector<double> > qL(N_var, vector<double>(5));
//         for (int k = 0; k < N_var; ++k)
//             for (int s = 0; s < 5; ++s)
//                 qL[k][s] = q[k][3 + s];
//         auto Ldot = compute_LeftBoundary_Flux(qL, left_bc);
//         for (int k = 0; k < N_var; ++k) rhs[0][k] = Ldot[k];
//     }

//     // 4b) 右端の特性境界（q_cons[-8:-3] → 5点 = N-8..N-4）
//     {
//         vector<vector<double> > qR(N_var, vector<double>(5));
//         for (int k = 0; k < N_var; ++k)
//             for (int s = 0; s < 5; ++s)
//                 qR[k][s] = q[k][N - 8 + s];
//         auto Rdot = compute_RightBoundary_Flux(qR, right_bc);
//         for (int k = 0; k < N_var; ++k) rhs[Nin - 1][k] = Rdot[k]; 
//     }

//     int i_start = 1;           // 物理セル index（0..Nin-1）。Wall/Force-Freeは1から
//     int i_end   = Nin - 1;     // Wall/Force-FreeはNin-2までループ (i < Nin-1)

//     // Neumann境界の処理
//     if (left_bc  == "Neumann") i_start -= 1; // i_start=0
//     if (right_bc == "Neumann") i_end   += 1; // i_end=Nin (i < Nin)

//     for (int i = i_start; i < i_end; ++i){
//         for (int k = 0; k < N_var; ++k){
//             rhs[i][k] = -(f_state[i+1][k] - f_state[i][k]) / dx;    
//         }
//     }

//     return rhs;
// };


void EulerSolver::run(double CFL, double t_end, string& scheme)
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
        ws_max = min(ws_max, MAX_SAFE_WAVESPEED); 
        ws_max = max(ws_max, MIN_SAFE_WAVESPEED);
        
        double dt_CFL = CFL * dx / ws_max; // CFL制限された安定なdt
        
        double dt_rem = t_end - time;
        double dt_exec = min(dt_CFL, dt_rem);

        if (dt_exec < 1e-12) {
             break; 
        }

        // --- 3. RK3ステップを実行 (dt_execを使用) ---

        // RK3-1
        apply_BC(q, leftBC, rightBC);
        auto L0 = compute_RHS_BVD(q, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q1[k][i+ng] = q[k][i+ng] + dt_exec * L0[i][k];
        
        apply_floor(q1); 
        apply_BC(q1, leftBC, rightBC); 

        // RK3-2
        apply_BC(q1, leftBC, rightBC);
        auto L1 = compute_RHS_BVD(q1, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q2[k][i+ng] = 0.75*q[k][i+ng] + 0.25*(q1[k][i+ng] + dt_exec * L1[i][k]);

        apply_floor(q2); 
        apply_BC(q2, leftBC, rightBC); 

        // RK3-3
        apply_BC(q2, leftBC, rightBC);
        auto L2 = compute_RHS_BVD(q2, dx, leftBC, rightBC, scheme); 
        for(int k=0;k<3;k++)
            for(int i=0;i<Nin;i++)
                q[k][i+ng] = (1.0/3.0)*q[k][i+ng]
                            + (2.0/3.0)*(q2[k][i+ng] + dt_exec * L2[i][k]);

        apply_floor(q);
        apply_BC(q, leftBC, rightBC);

        for(int i=ng; i<N-ng; ++i){
            if (isnan(q1[0][i]) || isnan(q1[1][i]) || isnan(q1[2][i])) {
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