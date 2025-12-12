#ifndef BVD_H
#define BVD_H

#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <array> 

struct THINC_face {
    double UL;   // left state at i+1/2
    double UR;   // right state at i-1/2
};

struct FaceState {
    std::vector<std::vector<double> > U_Left;
    std::vector<std::vector<double> > U_Right; 
};


// static inline bool BVD_prefer_THINC(
//     double UL_weno,
//     double  UR_weno,
//     double  UL_thinc,
//     double  UR_thinc )
// {
//     double BV_w = std::fabs(UR_weno  - UL_weno);
//     double BV_t = std::fabs(UR_thinc - UL_thinc);
//     return (BV_t < BV_w);
// }

static inline bool BVD_prefer_THINC(
    const std::array<double,3>& UL_w,
    const std::array<double,3>& UR_w,
    const std::array<double,3>& UL_t,
    const std::array<double,3>& UR_t)
{
    double BV_w = std::fabs(UR_w[0]-UL_w[0]) +
                  std::fabs(UR_w[1]-UL_w[1]) +
                  std::fabs(UR_w[2]-UL_w[2]);

    double BV_t = std::fabs(UR_t[0]-UL_t[0]) +
                  std::fabs(UR_t[1]-UL_t[1]) +
                  std::fabs(UR_t[2]-UL_t[2]);

    return (BV_t < BV_w);
}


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

class SCHEME {
protected:
    const double eps = 1e-5;
public:
    double phi_wenoJS(const std::vector<double>& q_char_ps);
    double phi_wenoZ(const std::vector<double>& q_char_ps);
    THINC_face phi_thinc(const std::vector<double>& q_char_ps);
};

class EulerSolver : public BaseSolver, public SCHEME {
private:
    int N;
    double dx;
    std::vector<std::vector<double> > U;
    const std::string leftBC, rightBC;
    std::vector<double> X_coords;
    long long cnt_THINC_all = 0;
    long long cnt_total_all = 0;

    // 内部ユーティリティ
    // q: conservative variables, f: fluxes, q_st: representative state (cell-averaged)
    void proj_to_char(
        const std::vector<std::vector<double> >& q,
        const std::vector<double>& q_st,
        std::vector<std::vector<double> >& q_char
    );

    // adv: flow direction ("positive" or "negative")
    FaceState reconstruct_WENO(
        const std::vector<std::vector<double> >& q, 
        const std::string& scheme
    );
    FaceState reconstruct_THINC(const std::vector<std::vector<double> >& q);

    std::vector<std::vector<double> > compute_Flux(
        const std::vector<std::vector<double> >& q,
        const std::vector<std::vector<double> > UL,
        const std::vector<std::vector<double> > UR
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
    std::vector<std::vector<double> > compute_RHS_BVD(
        const std::vector<std::vector<double> >& q,
        double dx, 
        const std::string &left_bc, 
        const std::string &right_bc, 
        const std::string &scheme
    );

    void reset_BVD_counter() {
        cnt_THINC_all = 0;
        cnt_total_all = 0;
    }

    void print_BVD_usage() const {
        std::cout << "THINC usage: "
                  << cnt_THINC_all << "/" << cnt_total_all
                  << " ("
                  << (cnt_total_all > 0 ? double(cnt_THINC_all)/cnt_total_all : 0.0)
                  << ")"
                  << std::endl;
    }


    //時間発展
    void run(double CFL, double t_end, std::string& scheme);
    void save_results(const std::string& filename) const;
};

#endif