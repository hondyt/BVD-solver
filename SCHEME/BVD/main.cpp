#include <iostream>
#include <string>
#include "BVD.h"

using namespace std;

int main() {
    vector<string> scheme(1);
    scheme[0] = "WENO-JS";
    // scheme[1] = "WENO-Z";
    // scheme[2] = "WENO-Zplus";
    // scheme[3] = "WENO-M";
    // scheme[4] = "WENO-AO";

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

    if (type == "123") {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.01;
    } else if (type == "Shockdensity") {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.01;
    } if (type == "blastwave"){
        leftBC  = "Wall"; 
        rightBC = "Neumann";
        CFL = 0.01;
        t_end = 0.038;
    } else {
        leftBC  = "Neumann";
        rightBC = "Neumann";
        CFL = 0.1;
    }

    for(int i=0; i<scheme.size(); ++i){
        EulerSolver solver(nx, gamma, leftBC,rightBC);

        solver.initialize(type, X_min, X_max);

        solver.reset_BVD_counter();
        solver.run(CFL, t_end, scheme[i]);
        solver.print_BVD_usage();

        string output_dir = "/Users/hondashoki/Desktop/BVD/code/Result/BVD/CSV";
        
        string t_end_str = to_string(t_end);
        string filename = type + "_result_BVD.csv";
        string full_path = output_dir + "/" + filename;

        solver.save_results(full_path);
    }

    return 0;
}

//g++ main.cpp BVD.cpp -std=c++17 -O2 -o main.exe
