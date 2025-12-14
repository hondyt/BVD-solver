#include <iostream>
#include <string>
#include "WENO_liner.h"

using namespace std;

int main() {
    vector<string> scheme;
    scheme.push_back("WENO-JS");
    scheme.push_back("WENO-Z");
    scheme.push_back("WENO-Zplus");
    scheme.push_back("WENO-ZplusM");
    scheme.push_back("WENO-M");
    scheme.push_back("WENO-AO");


    int nx = 1000;
    int probType;

    cout << "1: Sin 2: Gaussian 3: square\n";
    cin >> probType;

    string type;
    if (probType == 1) type = "Sine";
    else if (probType == 2) type = "Gaussian";
    else if (probType == 3) type = "Square";
    else {
        cerr << "Invalid choice.\n";
        return 1;
    }

    double X_min = 0.0;
    double X_max = 1.0;
    double L = X_max - X_min;

    double a = 1.0;

    string leftBC  = "Periodic";
    string rightBC = "Periodic";

    double CFL = 0.4;

    double t_end = L / std::abs(a);

    for (int i = 0; i < (int)scheme.size(); ++i) {
        AdvectionSolver solver(nx, a, leftBC, rightBC);

        solver.initialize(type, X_min, X_max);

        solver.run(CFL, t_end, scheme[i]);

        string output_dir = "/Users/hondashoki/Desktop/BVD/code/Result/Advection/CSV";
        string filename = type + "_result_" + scheme[i] + ".csv";
        string full_path = output_dir + "/" + filename;

        solver.save_results(full_path, type);
    }

    return 0;

}
//g++ main.cpp WENO_liner.cpp -o main.exe 