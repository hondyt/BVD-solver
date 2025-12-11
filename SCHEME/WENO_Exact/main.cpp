#include <iostream>
#include <string>
#include "Exact.h"

using namespace std;

int main() {
    vector<string> scheme(2);
    scheme[0] = "WENO-JS";
    scheme[1] = "WENO-Z";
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
        nx = 10000;
        X_min = 0.00;  X_max = 1.00;
    } else if (type == "Shockdensity"){
        nx = 10000;
        X_min = -5.00; X_max = 5.00;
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
    } else if (type == "Shockdensity") {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.05;
    } else if (type == "123") {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.05;
    } else {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.4;
    }

    EulerSolver solver(nx, gamma, leftBC, rightBC);

    solver.initialize(type, X_min, X_max);

    solver.run(CFL, t_end, scheme[1]);

    string output_dir = "/Users/hondashoki/Desktop/BVD/code/Result/Exact/CSV";
    
    string t_end_str = to_string(t_end);
    string filename = type + "_exact.csv";
    string full_path = output_dir + "/" + filename;

    solver.save_results(full_path, type);

    return 0;
}
//g++ main.cpp Exact.cpp -std=c++17 -O2 -o main.exe