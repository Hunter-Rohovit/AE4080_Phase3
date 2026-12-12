#ifndef TRAJECTORY_H
#define TRAJECTORY_H

#include <vector>
#include "Aerodynamics.h"

//define a struct that represents the state of the vehicle
// (velocity, flight path angle, geometric altitude)

struct State {
    double V; // m/s, Velocity
    double Y; // rad, Flight path angle
    double h; // m, Geometric altitude
};

State TrajectoryEOM(const State &X, double m,
                    double Aref, double CL, double CD);

State RK4(const State &X, double dt, double m,
          double Aref, double CL, double CD);

// Stores the complete trajectory time history
struct Trajectory {
    std::vector<double> t; // s, Time
    std::vector<double> V; // m/s, Velocity
    std::vector<double> Y; // rad, Flight path angle
    std::vector<double> h; // m, Geometric altitude
};

//Function to integrate and return full trajectory
Trajectory CalculateTrajectory(const State &X0, double dt, double m, 
                               double Aref, double alpha, VehicleType vehicle);

#endif