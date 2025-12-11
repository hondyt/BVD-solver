#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <unistd.h> 

using namespace std;

class WENO5 {
private:
    double g1 = 1.0 / 10.0;
    double g2 = 3.0 / 5.0;
    double g3 = 3.0 / 10.0;
    double eps = 1e-6;
    double a;

public:
    WENO5(double a_) : a(a_) {}

    double left_calc(const vector<double>& u, int i) {
        double u1 = (1.0 / 3.0) * u[i - 2] - (7.0 / 6.0) * u[i - 1] + (11.0 / 6.0) * u[i];
        double u2 = -(1.0 / 6.0) * u[i - 1] + (5.0 / 6.0) * u[i] + (1.0 / 3.0) * u[i + 1];
        double u3 = (1.0 / 3.0) * u[i] + (5.0 / 6.0) * u[i + 1] - (1.0 / 6.0) * u[i + 2];

        double beta1 = (13.0 / 12.0) * pow(u[i - 2] - 2 * u[i - 1] + u[i], 2) +
                       (1.0 / 4.0) * pow(u[i - 2] - 4 * u[i - 1] + 3 * u[i], 2);
        double beta2 = (13.0 / 12.0) * pow(u[i - 1] - 2 * u[i] + u[i + 1], 2) +
                       (1.0 / 4.0) * pow(u[i - 1] - u[i + 1], 2);
        double beta3 = (13.0 / 12.0) * pow(u[i] - 2 * u[i + 1] + u[i + 2], 2) +
                       (1.0 / 4.0) * pow(3 * u[i] - 4 * u[i + 1] + u[i + 2], 2);

        double t1 = g1 / pow(eps + beta1, 2);
        double t2 = g2 / pow(eps + beta2, 2);
        double t3 = g3 / pow(eps + beta3, 2);

        double tsum = t1 + t2 + t3;
        double w1 = t1 / tsum;
        double w2 = t2 / tsum;
        double w3 = t3 / tsum;

        return w1 * u1 + w2 * u2 + w3 * u3;
    }

    double right_calc(const vector<double>& u, int i) {
        double u1 = -1.0 / 6.0 * u[i + 1] + 5.0 / 6.0 * u[i + 2] + 1.0 / 3.0 * u[i + 3];
        double u2 = 1.0 / 3.0 * u[i] + 5.0 / 6.0 * u[i + 1] - 1.0 / 6.0 * u[i + 2];
        double u3 = 11.0 / 6.0 * u[i - 1] - 7.0 / 6.0 * u[i] + 1.0 / 3.0 * u[i + 1];

        double beta1 = (13.0 / 12.0) * pow(u[i + 1] - 2 * u[i + 2] + u[i + 3], 2) +
                       (1.0 / 4.0) * pow(u[i + 1] - 4 * u[i + 2] + 3 * u[i + 3], 2);
        double beta2 = (13.0 / 12.0) * pow(u[i] - 2 * u[i + 1] + u[i + 2], 2) +
                       (1.0 / 4.0) * pow(u[i] - u[i + 2], 2);
        double beta3 = (13.0 / 12.0) * pow(u[i - 1] - 2 * u[i] + u[i + 1], 2) +
                       (1.0 / 4.0) * pow(3 * u[i - 1] - 4 * u[i] + u[i + 1], 2);

        double t1 = g1 / pow(eps + beta1, 2);
        double t2 = g2 / pow(eps + beta2, 2);
        double t3 = g3 / pow(eps + beta3, 2);

        double tsum = t1 + t2 + t3;
        double w1 = t1 / tsum;
        double w2 = t2 / tsum;
        double w3 = t3 / tsum;

        return w1 * u1 + w2 * u2 + w3 * u3;
    }

    inline double flux(double u) { return a * u; }

    inline double numerical_flux(double u_minus, double u_plus) {
        double alpha = fabs(a);
        double f_plus = 0.5 * (flux(u_minus) + alpha * u_minus);
        double f_minus = 0.5 * (flux(u_plus) - alpha * u_plus);
        return f_plus + f_minus;
    }

    vector<double> compute_rhs(const vector<double>& u, double dx) {
        int N = u.size();
        vector<double> rhs(N, 0.0);
        for (int i = 2; i < N - 3; i++) {
            double u_minus = left_calc(u, i);
            double u_plus = right_calc(u, i);
            double f_plus = numerical_flux(u_minus, u_plus);

            double u_minus_pre = left_calc(u, i - 1);
            double u_plus_pre = right_calc(u, i - 1);
            double f_minus = numerical_flux(u_minus_pre, u_plus_pre);

            rhs[i] = -(f_plus - f_minus) / dx;
        }
        return rhs;
    }

    vector<double> rk3_step(const vector<double>& u, double dt, double dx) {
        vector<double> k1 = compute_rhs(u, dx);
        vector<double> u1(u.size());
        for (size_t i = 0; i < u.size(); i++) u1[i] = u[i] + dt * k1[i];

        vector<double> k2 = compute_rhs(u1, dx);
        vector<double> u2(u.size());
        for (size_t i = 0; i < u.size(); i++) u2[i] = 0.75 * u[i] + 0.25 * (u1[i] + dt * k2[i]);

        vector<double> k3 = compute_rhs(u2, dx);
        vector<double> u_new(u.size());
        for (size_t i = 0; i < u.size(); i++) u_new[i] = (1.0 / 3.0) * u[i] + (2.0 / 3.0) * (u2[i] + dt * k3[i]);

        return u_new;
    }
};

void apply_periodic_bc(vector<double>& u) {
    for (int i = 0; i < 3; i++) {
        u[i] = u[u.size() - 6 + i];
        u[u.size() - 3 + i] = u[3 + i];
    }
}

void plot_animation(FILE* gp, const vector<double>& x, const vector<double>& u, const vector<double>& u_exact) {
    fprintf(gp, "set xrange [0:%f]\n", x.back());
    fprintf(gp, "set yrange [-1.2:1.2]\n");
    fprintf(gp, "plot '-' with lines title 'Numerical', '-' with lines title 'Exact'\n");

    // 数値解
    for (size_t i = 3; i < x.size()-3; i++) {
        fprintf(gp, "%lf %lf\n", x[i-3], u[i]);
    }
    fprintf(gp, "e\n");

    // 厳密解
    for (size_t i = 0; i < x.size()-6; i++) {
        fprintf(gp, "%lf %lf\n", x[i], u_exact[i]);
    }
    fprintf(gp, "e\n");

    fflush(gp);
}


int main() {
    cout << "1: sin wave, 2: step function, 3:Gaussian pulse" << endl;
    int value;
    cin >> value;

    double a = 1.0;
    int nx = 200;
    double xmin = 0.0, xmax = 2 * M_PI;
    double dx = (xmax - xmin) / (nx - 1);
    double dt = 0.4 * dx / fabs(a);

    vector<double> x(nx);
    for (int i = 0; i < nx; i++) x[i] = xmin + i * dx;

    vector<double> u(nx);
    if (value == 1) {
        // sin波
        for (int i = 0; i < nx; i++) u[i] = sin(x[i]);
    } else if (value == 2){
        // ステップ関数
        for (int i = 0; i < nx; i++) u[i] = (x[i] < M_PI) ? 1.0 : 0.0;
    }
    else{ 
        // Gaussian pulse
        double sigma = 0.2;
        for(int i=0;i<nx;i++) u[i] = exp(-pow(x[i]-M_PI,2)/(2*sigma*sigma));
    }

    // 周期境界のために拡張
    u.insert(u.begin(), 1, u[nx-3]);
    u.insert(u.begin()+1, 1, u[nx-2]);
    u.insert(u.begin()+2, 1, u[nx-1]);
    u.push_back(u[3]);
    u.push_back(u[4]);
    u.push_back(u[5]);

    WENO5 weno(a);
    double tmax = (value == 1) ? (8 * M_PI / a) : (2 * M_PI / a);
    double t = 0.0;

    FILE* gp = popen("gnuplot -persistent", "w");
    if (!gp) {
        cerr << "gnuplotを開けませんでした" << endl;
        return 1;
    }

    while (t < tmax) {
        apply_periodic_bc(u);
        u = weno.rk3_step(u, dt, dx);
        t += dt;
    }

    ofstream fout("WENO_output.csv");
    fout << "x,u\n";
    for (int i = 3; i < nx + 3; i++) fout << x[i - 3] << "," << u[i] << "\n";
    fout.close();

    cout << "結果を WENO_output.csv に保存しました。" << endl;

    fprintf(gp, "set title 'WENO5 Simulation'\n");
    fprintf(gp, "set xlabel 'x'\n");
    fprintf(gp, "set ylabel 'u'\n");
    fprintf(gp, "plot '-' with lines title 'WENO5', '-' with lines title 'Exact'\n");

    // while (t < tmax) {
    //     apply_periodic_bc(u);
    //     u = weno.rk3_step(u, dt, dx);
    //     t += dt;

    //     // 厳密解の計算
    //     vector<double> u_exact(nx);
    //     if (value == 1) {
    //         for (int i = 0; i < nx; i++) u_exact[i] = sin(x[i] - a*t);
    //     } else if (value == 2) {
    //         for (int i = 0; i < nx; i++) {
    //             double xi = fmod(x[i] - a*t + 2*M_PI, 2*M_PI);
    //             u_exact[i] = (xi < M_PI) ? 1.0 : 0.0;
    //         }
    //     } else {
    //         double x0 = M_PI;
    //         double sigma = 0.2;
    //         for (int i = 0; i < nx; i++)
    //             u_exact[i] = exp(-pow(x[i]-x0 - a*t, 2)/(2*sigma*sigma));
    //     }

    //     plot_animation(gp, x, u, u_exact);
    //     usleep(1000);
    // }



    // 数値解
    for (int i = 3; i < nx+3; i++) {
        fprintf(gp, "%lf %lf\n", x[i-3], u[i]);
    }
    fprintf(gp, "e\n");

    // 厳密解
    double x0 = M_PI;
    double sigma = 0.2;
    for (int i = 0; i < nx; i++) {
        double exact;
        if (value == 1) {
            exact = sin(x[i] - a*tmax);
        } else if(value == 2){
            double xi = fmod(x[i] - a*tmax + 2*M_PI, 2*M_PI);
            exact = (xi < M_PI) ? 1.0 : 0.0;
        } else{
            double xi = x[i] - a*tmax;
            exact = exp(-pow(xi - x0, 2)/(2*sigma*sigma));
        }

        fprintf(gp, "%lf %lf\n", x[i], exact);
    }

    fprintf(gp, "e\n");

    fflush(gp);
    pclose(gp);



    return 0;
}
