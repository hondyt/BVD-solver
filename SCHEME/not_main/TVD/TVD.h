#ifndef WENO_EULER_H
#define WENO_EULER_H

#include <vector>
#include <string>
using namespace std;

class BaseSolver {
protected:
    double gamma;
public:
    BaseSolver(double gamma_);

    //全領域のflux計算
    vector<vector<double> > phys_flux(const vector<vector<double> >& U);

    //局所最大波速
    vector<double> euler_wavespeed(const vector<vector<double> >& U);
};

class WENO {
protected:
    const double eps = 1e-5;
public:
    double phi_weno5(const vector<double>& f_char_ps ,const string& adv);
    double phi_wenoZ(const vector<double>& f_char_ps, const string& adv);
    double phi_TVD(const vector<double>& f_char_ps, const vector<double>& q_char_ps);
    double phi_TVD_MUSCL(const vector<double>& f_char_ps, const vector<double>& q_char_ps);
};

class EulerSolver : public BaseSolver, public WENO {
private:
    int N;
    double dx;
    vector<vector<double> > U;
    const string leftBC, rightBC;
    vector<double> X_coords;

    // 内部ユーティリティ
    // q: conservative variables, f: fluxes, q_st: representative state (cell-averaged)
    void proj_to_char(
        const vector<vector<double> >& q,
        const vector<vector<double> >& f,
        const vector<double>& q_st,
        vector<vector<double> >& q_char, 
        vector<vector<double> >& f_char
    );

    // adv: flow direction ("positive" or "negative")
    vector<vector<double> > compute_Char_Flux(
        const vector<vector<double> >& q, 
        const string& adv, 
        const string& scheme
    );

    //ghost cell のフラックス更新　時間微分値を返す
    vector<double> compute_LeftBoundary_Flux(const vector<vector<double> > &q,  const string &bc_type);
    vector<double> compute_RightBoundary_Flux(const vector<vector<double> > &q,  const string &bc_type);

public:
    EulerSolver(int N_, double gamma_, const string &left, const string &right);

    //初期条件(sod,lax.123,Shockdensity,blastwave)
    void initialize(const string& type, double X_min, double X_max);

    //update ghost cell
    void apply_BC(
        vector<vector<double> > &q, 
        const string &left_bc, 
        const string &right_bc
    );

    //rhs
    vector<vector<double> > compute_RHS(
        const vector<vector<double> >& q,
        double dx, 
        const string &adv, 
        const string &left_bc, 
        const string &right_bc, 
        const string &scheme
    );

    //時間発展
    void run(double CFL, double t_end);
    void save_results(const string& filename) const;
};

#endif