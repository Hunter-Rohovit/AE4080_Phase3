#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <string>
#include "trajectory.h"
#include "Aerodynamics.h"

constexpr double PI = 3.14159265358979323846;

// Export trajectory history to a CSV file
void ExportTrajectory(const Trajectory &trajectory, const std::string &filename){

    std::ofstream file(filename);

    if(!file.is_open()){
        std::cerr << "Failed to open " << filename << std::endl;
        return;
    }

    file << "Time,Velocity,FlightPathAngle,Altitude\n";
    file << std::setprecision(12);

    for(size_t i = 0; i < trajectory.t.size(); i++){

        file << trajectory.t[i] << ","
             << trajectory.V[i] << ","
             << trajectory.Y[i] * 180.0 / PI << ","
             << trajectory.h[i] << "\n";
    }

    file.close();

    std::cout << filename << " exported successfully." << std::endl;
}

int main(){

    //Calculate baseline trajectory
    double gamma0 = -5.0 * PI / 180.0; //radians, initial flight path angle
    double v0 = 7823.9; //m/s, initial velocity
    double h0 = 120000; //m
    double alpha_cone = 0.0* PI / 180.0;
    double alpha_conoid = 18.0* PI / 180.0;

    //Define initial state vector
    State X0 = {v0, gamma0, h0};

    //integration time step
    double dt = 0.5; //s

    //Elliptic Cone geometry, mass
    double mass_cone = 500; //kg, mass
    double a = 1.5; //m, semi-major axis
    double b = 1.0; //m, smemi-minor axis
    double Aref_cone = PI * a * b;

    //Bi-Parabolic Conoid geometry, mass
    double mass_conoid = 500; //kg, mass
    double m = 1.123812; //helper variable m
    double c = 1.2; //scale factor
    double delta_c1 = 30.0 * PI / 180.0; //deflection angle
    double Aref_conoid = (4.0/3.0) * c *c *pow((m/cos(delta_c1)),3);

    
    Trajectory cone_trajectory = CalculateTrajectory(X0, dt, 
        mass_cone, Aref_cone, alpha_cone, VehicleType::Cone);

    Trajectory conoid_trajectory = CalculateTrajectory(X0, dt, 
        mass_conoid, Aref_conoid, alpha_conoid, VehicleType::Conoid);
    
    // Export trajectory data
    ExportTrajectory(cone_trajectory, "cone_trajectory.csv");
    ExportTrajectory(conoid_trajectory, "conoid_trajectory.csv");
    

    return 0;
}