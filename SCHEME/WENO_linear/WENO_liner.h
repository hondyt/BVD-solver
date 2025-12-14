#ifndef WENO_LINEAR_H
#define WENO_LINEAR_H

#include <vector>
#include <string>
#include <cmath>

class WENO {
protected:
    const double eps = 1e-5;
public:
    double phi_linear5(const std::vector<double>& q);
    double phi_wenoJS(const std::vector<double>& q);
    double phi_wenoZ(const std::vector<double>& q);
    double phi_wenoZplus(const std::vector<double>& q, double dx);
    double phi_wenoZplusM(const std::vector<double>& q);
    double phi_wenoM(const std::vector<double>& q);
    double phi_wenoAO(const std::vector<double>& q);
};

class AdvectionSolver : public WENO {
private:
    int N;
    double dx;
    double final_time;
    double a;

    std::vector<double> u;
    std::string leftBC, rightBC;
    std::vector<double> X_coords;

    double flux(double q) const { return a * q; }
    double max_wavespeed() const { return std::abs(a); }

    // fp,fm から界面フラックス F_{i+1/2} を作る
    std::vector<double> reconstruct_flux_half(
        const std::vector<double>& q,
        const std::string& scheme
    );

public:
    AdvectionSolver(int N_, double a_, const std::string& left, const std::string& right);

    void initialize(const std::string& type, double X_min, double X_max);

    void apply_BC(std::vector<double>& q,
                  const std::string& left_bc,
                  const std::string& right_bc);

    std::vector<double> compute_RHS(const std::vector<double>& q,
                                    double dx,
                                    const std::string& left_bc,
                                    const std::string& right_bc,
                                    const std::string& scheme);

    void compute_exact_advection(const std::string& type,
                                 const std::vector<double>& X,
                                 double t,
                                 std::vector<double>& u_e) const;

    void run(double CFL, double t_end, const std::string& scheme);
    void save_results(const std::string& filename, const std::string& type) const;
};

#endif
