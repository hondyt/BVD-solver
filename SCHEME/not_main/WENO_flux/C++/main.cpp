#include <iostream>
#include <string>
#include "WENO.h"

using namespace std;

int main() {
    int nx = 1000;
    int probType;

    cout << "1: Sod Problem, 2: Lax Problem, 3: 123, 4: Shockdensity, 5: blastwave\n";
    cin >> probType;

    string type;
    if (probType == 1) type = "Sod";
    else if (probType == 2) type = "Lax";
    else if (probType == 3) type = "123";
    else if (probType == 4) type = "Shockdensity";
    else if (probType == 5) type = "blastwave";
    else {
        cerr << "Invalid choice.\n";
        return 1;
    }

    double X_max, X_min;
    if (type == "blastwave"){
        X_min = 0.00;  X_max = 1.00;
    } else{
        X_min = -5.00; X_max = 5.00;
    }

    double gamma = 1.4;
    double CFL;
    double t_end = 0.2;

    string leftBC;
    string rightBC;

    if (type == "blastwave"){
        leftBC  = "Wall"; 
        rightBC = "Neumann";
        CFL = 0.05;
        t_end = 0.038;
    } else {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.4;
    }

    EulerSolver solver(nx, gamma, leftBC,rightBC);

    solver.initialize(type, X_min, X_max);

    solver.run(CFL, t_end);

    string output_dir = "/Users/hondashoki/Desktop/BVD/code/Result/WENO_flux/CSV";
    
    string filename = type + "_result_WENO_flux.csv";
    string full_path = output_dir + "/" + filename;

    solver.save_results(full_path);

    return 0;
}
