// Standalone trajectory generator. Compile separately from main.cpp.
#include <iostream>
#include <cmath>
#include <vector>
#include "Aerodynamics.h"
#include "Tools.h"

const double PI = 3.14159265;

int main() {

    std::cout << "Program started" << std::endl;

    //cone geometry
    double a = 1.5;// m
    double b = 1.0;// m

    // conid geometry
    double SF = 1.2; //scale factor
    double deltaC = 30.0 * PI / 180.0;    // rad, deflection angle
    std::vector<Vehicle> vehicles = {
        { "cone",   VehicleType::Cone,   500.0, PI * a * b,
          { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0 } },
        { "conoid", VehicleType::Conoid, 500.0, (4.0 / 3.0) * SF * SF * pow((1.123812 / cos(deltaC)), 3),
          { 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0 } }
    };

    // Generate trajectories only; no heating calculations.
    SweepTrajs(vehicles, "sweep_trajectories");
    return 0;

}