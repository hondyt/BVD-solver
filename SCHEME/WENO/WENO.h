#ifndef WENO_H
#define WENO_H

#include <vector>
#include <string>

class BaseSolver {
protected:
    double gamma;
public:
    BaseSolver(double gamma_);

    //全領域のflux計算
    std::vector<std::vector<double> > phys_flux(const std::vector<std::vector<double> >& U);
    std::vector<double> flux_cal(const std::vector<double> & U);

    //局所最大波速
    std::vector<double> euler_wavespeed(const std::vector<std::vector<double> >& U);
};

class WENO {
protected:
    const double eps = 1e-5;
public:
    double phi_linear5(const std::vector<double>& q_char_ps);
    double phi_wenoJS(const std::vector<double>& q_char_ps);
    double phi_wenoZ(const std::vector<double>& q_char_ps);
    double phi_wenoZplus(const std::vector<double>& q_char_ps, double dx);
    double phi_wenoZplusM(const std::vector<double>& q_char_ps, double dx);
    double phi_wenoM(const std::vector<double>& q_char_ps);
    double phi_wenoAO(const std::vector<double>& q_char_ps);
};

class EulerSolver : public BaseSolver, public WENO {
private:
    int N;
    double dx;
    double final_time;
    std::vector<std::vector<double> > U;
    const std::string leftBC, rightBC;
    std::vector<double> X_coords;

    // 内部ユーティリティ
    // q: conservative variables, f: fluxes, q_st: representative state (cell-averaged)
    void proj_to_char(
        const std::vector<std::vector<double> >& q,
        const std::vector<double>& q_st,
        std::vector<std::vector<double> >& q_char
    );

    // adv: flow direction ("positive" or "negative")
    std::vector<std::vector<double> > compute_Char_Flux(
        const std::vector<std::vector<double> >& q, 
        const std::string& scheme
    );

    //ghost cell のフラックス更新　時間微分値を返す
    std::vector<double> compute_LeftBoundary_Flux(const std::vector<std::vector<double> > &q,  const std::string &bc_type);
    std::vector<double> compute_RightBoundary_Flux(const std::vector<std::vector<double> > &q,  const std::string &bc_type);

public:
    EulerSolver(int N_, double gamma_, const std::string &left, const std::string &right);

    //初期条件(sod,lax.123,Shockdensity,blastwave)
    void initialize(const std::string& type, double X_min, double X_max);

    //update ghost cell
    void apply_BC(
        std::vector<std::vector<double> > &q, 
        const std::string &left_bc, 
        const std::string &right_bc
    );

    //rhs
    std::vector<std::vector<double> > compute_RHS(
        const std::vector<std::vector<double> >& q_cons,
        double dx, 
        const std::string &left_bc, 
        const std::string &right_bc, 
        const std::string &scheme
    );

    //厳密解
    void compute_exact_riemann(
    const std::string& type,
    const std::vector<double>& X,
    double t,
    std::vector<double>& rho_e,
    std::vector<double>& u_e,
    std::vector<double>& P_e
    ) const;

    //時間発展
    void run(double CFL, double t_end, const std::string &scheme);
    void save_results(const std::string& filename, const std::string& type) const;
};

#endif