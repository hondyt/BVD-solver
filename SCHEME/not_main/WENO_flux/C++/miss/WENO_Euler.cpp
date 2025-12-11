#include "WENO_Euler.h"
#include <algorithm>
using namespace std;

void update_ghost
(vector<vector<double> >& U, string left_bc, string right_bc){
    int ng = 3;
    int N = U[0].size();

    if(left_bc == "Wall"){
        for(int i=0;i<ng;++i){
           U[0][2-i] = U[0][ng+i];
           U[1][2-i] = -U[1][ng+i];
           U[2][2-i] = U[2][ng+i]; 
        }
    }else{
        for(int i=0;i<ng;++i){
           U[0][i] = U[0][ng];
           U[1][i] = U[1][ng];
           U[2][i] = U[2][ng]; 
        }
    }
    
    if(right_bc == "Wall"){
        for(int i=0;i<ng;++i){
            U[0][N-ng+i] = U[0][N-ng-1-i];
            U[1][N-ng+i] = -U[1][N-ng-1-i];
            U[2][N-ng+i] = U[2][N-ng-1-i];
        }
    }else{
        for(int i=0;i<ng;++i){
           U[0][N-ng+i] = U[0][N-ng-1];
           U[1][N-ng+i] = U[1][N-ng-1];
           U[2][N-ng+i] = U[2][N-ng-1]; 
        }
    }

};

BaseSolver::BaseSolver(double gamma): gamma(gamma){};

vector <vector<double> > BaseSolver::rk3_step 
(const vector< vector<double> >& U_bar, double dt, double dx, int ng,string left_bc, string right_bc){
        auto U = U_bar;
        update_ghost(U, left_bc, right_bc);
        auto k1 = compute_rhs(U, dx);
        auto U1 = U_bar;
        for (size_t j = 0; j < U_bar.size(); ++j)
            for (size_t i = ng; i < U_bar[0].size()-ng; ++i)
                U1[j][i] += k1[j][i] * dt;

        update_ghost(U1, left_bc, right_bc);
        auto k2 = compute_rhs(U1, dx);
        auto U2 = U_bar;
        for (size_t j = 0; j < U_bar.size(); ++j)
            for (size_t i = ng; i < U_bar[0].size()-ng; ++i)
                U2[j][i] = 0.75*U_bar[j][i]+0.25*(U1[j][i]+k2[j][i]*dt);

        update_ghost(U2, left_bc, right_bc);
        auto k3 = compute_rhs(U2, dx);
        auto U_out = U_bar;
        for (size_t j = 0; j < U_bar.size(); ++j)
            for (size_t i = ng; i < U_bar[0].size()-ng; ++i)
                U_out[j][i] = (1.0/3.0)*U_bar[j][i] + (2.0/3.0)*(U2[j][i] + k3[j][i]*dt);
        
        update_ghost(U_out, left_bc, right_bc); 

        return U_out;
};

WENO5::WENO5(){
    g1 = 1.0/10.0;
    g2 = 3.0/5.0;
    g3 = 3.0/10.0;
    eps = 1e-6;
};

double WENO5::left_calculation
(const vector<double>& u_bar, int i){
        double u1 = (1.0/3.0)*u_bar[i-2] - (7.0/6.0)*u_bar[i-1] + (11.0/6.0)*u_bar[i];
        double u2 = -(1.0/6.0)*u_bar[i-1] + (5.0/6.0)*u_bar[i] + (1.0/3.0)*u_bar[i+1];
        double u3 = (1.0/3.0)*u_bar[i] + (5.0/6.0)*u_bar[i+1] - (1.0/6.0)*u_bar[i+2];

        double beta1 = (13.0/12.0)*(u_bar[i-2]-2*u_bar[i-1]+u_bar[i])*(u_bar[i-2]-2*u_bar[i-1]+u_bar[i]) +
            (1.0/4.0)*(u_bar[i-2] - 4*u_bar[i-1]+3*u_bar[i])*(u_bar[i-2] - 4*u_bar[i-1]+3*u_bar[i]);
        double beta2 = (13.0/12.0)*(u_bar[i-1]-2*u_bar[i]+u_bar[i+1])*(u_bar[i-1]-2*u_bar[i]+u_bar[i+1]) + 
            (1.0/4.0)*(u_bar[i-1] - u_bar[i+1])*(u_bar[i-1] - u_bar[i+1]);
        double beta3 = (13.0/12.0)*(u_bar[i]-2*u_bar[i+1]+u_bar[i+2])*(u_bar[i]-2*u_bar[i+1]+u_bar[i+2]) +
            (1.0/4.0)*(3*u_bar[i] - 4*u_bar[i+1]+u_bar[i+2])*(3*u_bar[i] - 4*u_bar[i+1]+u_bar[i+2]);

        double t1 = g1/((eps + beta1)*(eps + beta1));
        double t2 = g2/((eps + beta2)*(eps + beta2));
        double t3 = g3/((eps + beta3)*(eps + beta3));

        double tsum = t1 + t2 + t3;
        double w1 = t1/tsum;
        double w2 = t2/tsum;
        double w3 = t3/tsum;

        return w1 * u1 + w2 * u2 + w3 * u3;
};

double WENO5::right_calculation(const vector<double>& u_bar, int i)
{
    double u1 = (1.0/3.0)*u_bar[i+2] - (7.0/6.0)*u_bar[i+1] + (11.0/6.0)*u_bar[i];
    double u2 = -(1.0/6.0)*u_bar[i+1] + (5.0/6.0)*u_bar[i] + (1.0/3.0)*u_bar[i-1];
    double u3 = (1.0/3.0)*u_bar[i] + (5.0/6.0)*u_bar[i-1] - (1.0/6.0)*u_bar[i-2];

    double beta1 = (13.0/12.0)*(u_bar[i+2]-2*u_bar[i+1]+u_bar[i])*(u_bar[i+2]-2*u_bar[i+1]+u_bar[i])
                 + 0.25*(u_bar[i+2]-4*u_bar[i+1]+3*u_bar[i])*(u_bar[i+2]-4*u_bar[i+1]+3*u_bar[i]);
    double beta2 = (13.0/12.0)*(u_bar[i+1]-2*u_bar[i]+u_bar[i-1])*(u_bar[i+1]-2*u_bar[i]+u_bar[i-1])
                 + 0.25*(u_bar[i+1]-u_bar[i-1])*(u_bar[i+1]-u_bar[i-1]);
    double beta3 = (13.0/12.0)*(u_bar[i]-2*u_bar[i-1]+u_bar[i-2])*(u_bar[i]-2*u_bar[i-1]+u_bar[i-2])
                 + 0.25*(3*u_bar[i]-4*u_bar[i-1]+u_bar[i-2])*(3*u_bar[i]-4*u_bar[i-1]+u_bar[i-2]);

    double t1 = g1 / pow(eps + beta1, 2);
    double t2 = g2 / pow(eps + beta2, 2);
    double t3 = g3 / pow(eps + beta3, 2);

    double tsum = t1 + t2 + t3;
    return (t1*u1 + t2*u2 + t3*u3) / tsum;
}

EulerSolver:: EulerSolver(double gamma): BaseSolver(gamma),WENO5(){};

void EulerSolver::conservative_to_avg_state
(const vector<double> & Ui, vector<double> & Ui1, double& rho, double& u, double& p, double& c, double& H){
    double rhoL = Ui[0];
    double uL   = Ui[1] / rhoL;
    double EL   = Ui[2];
    double pL   = (gamma - 1.0)*(EL - 0.5*rhoL*uL*uL);

    double rhoR = Ui1[0];
    double uR   = Ui1[1] / rhoR;
    double ER   = Ui1[2];
    double pR   = (gamma - 1.0)*(ER - 0.5*rhoR*uR*uR);

    rho = 0.5*(rhoL + rhoR);
    u   = 0.5*(uL   + uR);
    p   = 0.5*(pL   + pR);

    rho = max(rho,1e-12);
    p   = max(p,1e-12);

    c = sqrt(gamma * p / rho);
    H = (p/(rho*(gamma-1))) + 0.5*u*u;
};

vector<double> EulerSolver::multiply_matrix_vector
(const vector<vector<double> >& M, const vector<double>& V){
    vector<double> result(3, 0.0);
    for(int i= 0;i<3;++i){
        for(int j=0;j<3;++j){
            result[i] += M[i][j]*V[j];
        }
    }
    return result;
};

vector<vector<double> > EulerSolver::get_right_eigenvectors
(double rho, double u, double c){
    vector<vector<double> > R(3, vector<double>(3));
    double gm1 = gamma - 1.0;

    R[0][0] = 1.0;
    R[1][0] = u - c;
    R[2][0] = (c*c/gm1) + 0.5*u*u -u*c;

    R[0][1] = 1.0;
    R[1][1] = u;
    R[2][1] = 0.5*u*u;

    R[0][2] = 1.0;
    R[1][2] = u + c;
    R[2][2] = (c*c/gm1) + 0.5*u*u + u*c;

    return R;
};

vector<vector<double> > EulerSolver::get_left_eigenvectors(
    double rho, double u, double c){
    vector<vector<double> > L(3, vector<double>(3));

    double gm1 = gamma - 1.0;
    double c2 = c * c;

    L[0][0] = 0.5 * (0.5 * gm1 * (u / c) * (u / c) + (u / c));
    L[1][0] = 1.0 - 0.5 * gm1 * (u / c) * (u / c);
    L[2][0] = 0.5 * (0.5 * gm1 * (u / c) * (u / c) - (u / c));

    L[0][1] = -(0.5 / c) * (gm1 * (u / c) + 1.0);
    L[1][1] = gm1 * u / (c * c);
    L[2][1] = -(0.5 / c) * (gm1 * (u / c) - 1.0);

    L[0][2] = (gm1) / (2.0 * c * c);
    L[1][2] = -(gm1) / (c * c);
    L[2][2] = (gm1) / (2.0 * c * c);

    return L;
}


vector<double> EulerSolver::primitive_to_conservative
(double rho, double u, double p){
    double E = p/(gamma - 1.0) + 0.5*rho*u*u;
    vector <double> tmp(3);
    tmp[0] = rho;
    tmp[1] = rho*u;
    tmp[2] = E;
    return tmp;
};

void EulerSolver::conservative_to_primitive
(const vector<double>& U, double& rho, double& u, double& p){
    const double rho_min = 1e-12, p_min = 1e-12;
    rho = max(U[0], rho_min);
    u   = U[1] / rho;
    double E = U[2];
    double e = E - 0.5 * rho * u * u;
    double p_raw = (gamma - 1.0) * e;
    p = max(p_raw, p_min);
};

vector<double> EulerSolver::flux
(const vector<double>& U){
    double rho,u,p;
    conservative_to_primitive(U,rho,u,p);
    vector<double> tmp(3);
    tmp[0] = rho*u;
    tmp[1] = p + (rho*u*u);
    tmp[2] = (U[2]+p)*u;
    return tmp;

};


vector<double> EulerSolver::numerical_flux_Euler
(const vector<double>& U_minus, const vector<double>& U_plus){
    double rho_m, u_m, p_m;
    double rho_p, u_p, p_p;
    conservative_to_primitive(U_minus,rho_m, u_m, p_m);
    conservative_to_primitive(U_plus,rho_p, u_p, p_p);

    rho_m = max(rho_m, 1e-12);
    rho_p = max(rho_p, 1e-12);
    p_m   = max(p_m, 1e-12);
    p_p   = max(p_p, 1e-12);

    auto F_minus = flux(U_minus);
    auto F_plus = flux(U_plus);

    //ここの右側左側の速度について修正
    double c_m = sqrt(gamma * max(p_m / rho_m, 1e-12));
    double c_p = sqrt(gamma * max(p_p / rho_p, 1e-12));

    double alpha = max(fabs(u_m) + c_m, fabs(u_p) + c_p);
    alpha = max(alpha, 1e-3);

    vector<double> F(3);
    for (int i = 0; i < 3; ++i)
        F[i] = 0.5*(F_minus[i]+F_plus[i]) - 0.5*alpha*(U_plus[i]-U_minus[i]);

    return F;
};

vector<double> EulerSolver::numerical_flux_HLL(
    const vector<double>& U_L, const vector<double>& U_R)
{
    double rho_L, u_L, p_L;
    double rho_R, u_R, p_R;
    conservative_to_primitive(U_L, rho_L, u_L, p_L);
    conservative_to_primitive(U_R, rho_R, u_R, p_R);

    rho_L = max(rho_L, 1e-12);
    rho_R = max(rho_R, 1e-12);
    p_L   = max(p_L,   1e-12);
    p_R   = max(p_R,   1e-12);

    double c_L = sqrt(gamma * p_L / rho_L);
    double c_R = sqrt(gamma * p_R / rho_R);

    double S_L = min(u_L - c_L, u_R - c_R);
    double S_R = max(u_L + c_L, u_R + c_R);

    auto F_L = flux(U_L);
    auto F_R = flux(U_R);

    vector<double> F(3);

    if (S_L >= 0.0) {
        F = F_L;
    } else if (S_R <= 0.0) {
        F = F_R;
    } else {
        for (int i = 0; i < 3; ++i) {
            double denom = S_R - S_L;
            if (fabs(denom) < 1e-12) {
                for (int i=0;i<3;++i) F[i] = 0.5*(F_L[i] + F_R[i]);
            } else {
                for (int i=0;i<3;++i)
                    F[i] = (S_R * F_L[i] - S_L * F_R[i] + S_L * S_R * (U_R[i] - U_L[i])) / denom;
            }
        }
    }

    return F;
}


vector< vector<double> > EulerSolver::compute_rhs
(const vector<vector<double> >& U_bar, double dx){
    auto U = U_bar;
    int N_total = U[0].size();
    vector< vector<double> > rhs(3, vector<double>(N_total, 0.0));

    // vector<double> rho_c(N_total), u_c(N_total), p_c(N_total), c_c(N_total), H_c(N_total);
    // for(int i = 2; i < N_total-3; ++i){
    //     vector<double> U_i(3);
    //     vector<double> U_i1(3);
    //     for(int k=0;k<3;++k){
    //         U_i[k]=U_bar[k][i];
    //         U_i1[k]=U_bar[k][i+1];
    //     }
    //     conservative_to_avg_state(U_i, U_i1, rho_c[i], u_c[i], p_c[i], c_c[i], H_c[i]);
    // }

    for(int i=3;i<N_total-3;++i){
        vector<double> U_L(3), U_R(3);
        for (int k = 0; k < 3; ++k) {
            U_L[k] = U[k][i];     // 左セル
            U_R[k] = U[k][i+1];   // 右セル
        }

        // --- (2) 平均状態を計算 ---
        double rho_L, u_L, p_L;
        double rho_R, u_R, p_R;

        conservative_to_primitive(U_L, rho_L, u_L, p_L);
        conservative_to_primitive(U_R, rho_R, u_R, p_R);

        double rho_avg = 0.5 * (rho_L + rho_R);
        double u_avg   = 0.5 * (u_L + u_R);
        double p_avg   = 0.5 * (p_L + p_R);
        p_avg   = max(p_avg, 1e-12);
        rho_avg = max(rho_avg, 1e-12);

        double c_avg = sqrt(gamma * p_avg / rho_avg);

        // --- (3) 界面 i+1/2 に対応する L,R を構築 ---
        auto L_common = get_left_eigenvectors(rho_avg, u_avg, c_avg);
        auto R_common = get_right_eigenvectors(rho_avg, u_avg, c_avg);


        //L*U & L*F
        vector<vector<double> > V(3, vector<double>(6));
        vector<vector<double> > G(3, vector<double>(6));

        
        for(int j=0;j<6;++j){
            int idx = i - 2 + j;
            vector<double> U_k(3), F_k(3);
            for (int k = 0; k < 3; ++k) U_k[k] = U[k][idx];
            F_k = flux(U_k);

            auto wU = multiply_matrix_vector(L_common,U_k);
            auto wF = multiply_matrix_vector(L_common,F_k);

            for(int k=0;k<3;++k){
                V[k][j] = wU[k];
                G[k][j] = wF[k];
            }
        }
        //WENO
        vector<double> V_minus(3), V_plus(3);
        vector<double> G_minus(3), G_plus(3);

        for(int j=0;j<3;++j){
            V_minus[j] = right_calculation(V[j],3);
            V_plus[j]  =  left_calculation(V[j],2);

            G_minus[j] = right_calculation(G[j],3);
            G_plus[j]  =  left_calculation(G[j],2);
        }

        // double ws = fabs(u_c[i]) + c_c[i];
        vector<double> F_plus_char(3), F_minus_char(3);
        double c_L = sqrt(gamma * max(p_L / rho_L, 1e-12));
        double c_R = sqrt(gamma * max(p_R / rho_R, 1e-12));
        double alpha_local = max(fabs(u_L) + c_L, fabs(u_R) + c_R);
        for(int k=0; k<3;++k){
            F_minus_char[k] = 0.5*(G_minus[k] + alpha_local * V_minus[k]);
            F_plus_char[k] = 0.5*(G_plus[k] - alpha_local * V_plus[k]);
        }
        //G->F
        vector<double> F_plus = multiply_matrix_vector(R_common, F_plus_char);
        vector<double> F_minus = multiply_matrix_vector(R_common, F_minus_char);

        vector<double> U_L_pre(3), U_R_pre(3);
        for (int k = 0; k < 3; ++k) {
            U_L_pre[k] = U[k][i-1];
            U_R_pre[k] = U[k][i];
        }
        double rho_Lp, u_Lp, p_Lp;
        double rho_Rp, u_Rp, p_Rp;
        conservative_to_primitive(U_L_pre, rho_Lp, u_Lp, p_Lp);
        conservative_to_primitive(U_R_pre, rho_Rp, u_Rp, p_Rp);

        double rho_avg_pre = 0.5 * (rho_Lp + rho_Rp);
        double u_avg_pre   = 0.5 * (u_Lp + u_Rp);
        double p_avg_pre   = 0.5 * (p_Lp + p_Rp);
        p_avg_pre   = max(p_avg_pre, 1e-12);
        rho_avg_pre = max(rho_avg_pre, 1e-12);

        double c_avg_pre = sqrt(gamma * p_avg_pre / rho_avg_pre);
        double H_avg_pre = (p_avg_pre / (rho_avg_pre * (gamma - 1.0))) + 0.5 * u_avg_pre * u_avg_pre;

        auto L_common_pre = get_left_eigenvectors(rho_avg_pre, u_avg_pre, c_avg_pre);
        auto R_common_pre = get_right_eigenvectors(rho_avg_pre, u_avg_pre, c_avg_pre);
        double c_Lp = sqrt(gamma * max(p_Lp / rho_Lp, 1e-12));
        double c_Rp = sqrt(gamma * max(p_Rp / rho_Rp, 1e-12));
        double alpha_local_pre = max(fabs(u_Lp) + c_Lp, fabs(u_Rp) + c_Rp);
        vector<vector<double> > V_pre(3, vector<double>(6));
        vector<vector<double> > G_pre(3, vector<double>(6));
        
        for(int j=0;j<6;++j){
            int idx = (i-1) - 2 + j;
            vector<double> U_k_pre(3), F_k_pre(3);
            for (int k = 0; k < 3; ++k) U_k_pre[k] = U[k][idx];
            F_k_pre = flux(U_k_pre);

            auto wU_pre = multiply_matrix_vector(L_common_pre,U_k_pre);
            auto wF_pre = multiply_matrix_vector(L_common_pre,F_k_pre);

            for(int k=0;k<3;++k){
                V_pre[k][j] = wU_pre[k];
                G_pre[k][j] = wF_pre[k];
            }
        }
        //WENO
        vector<double> V_minus_pre(3), V_plus_pre(3);
        vector<double> G_minus_pre(3), G_plus_pre(3);

        for(int j=0;j<3;++j){
            V_minus_pre[j] = right_calculation(V_pre[j],3);
            V_plus_pre[j]  =  left_calculation(V_pre[j],2);

            G_minus_pre[j] = right_calculation(G_pre[j],3);
            G_plus_pre[j]  =  left_calculation(G_pre[j],2);
        }

        vector<double> F_plus_char_pre(3), F_minus_char_pre(3);
        for(int k=0; k<3;++k){
            F_minus_char_pre[k] = 0.5*(G_minus_pre[k] + alpha_local_pre * V_minus_pre[k]);
            F_plus_char_pre[k] = 0.5*(G_plus_pre[k] - alpha_local_pre * V_plus_pre[k]);
        }
        //G->F
        vector<double> F_plus_pre = multiply_matrix_vector(R_common_pre, F_plus_char_pre);
        vector<double> F_minus_pre = multiply_matrix_vector(R_common_pre, F_minus_char_pre);

        //rhs
        vector<double> F_interface_ip(3);
        for(int k=0;k<3;k++) F_interface_ip[k] = F_plus[k] + F_minus[k];

        // 左側界面（i-1/2）
        vector<double> F_interface_im(3);
        for(int k=0;k<3;k++) F_interface_im[k] = F_plus_pre[k] + F_minus_pre[k];
        // RHS
        for(int j=0;j<3;++j){
            rhs[j][i] = -(F_interface_ip[j] - F_interface_im[j]) / dx;
        }
    }

    return rhs;
};

