
#pragma once

//heating.h

#include <vector>
#include "trajectory.h"


struct HeatingData {
    std::vector<double> t;   // time, seconds
    std::vector<double> qstag;   // W/cm^2
    std::vector<double> qref;   // W/cm^2
    double qmax_stag = 0.0;      // W/cm^2
    double qload_stag = 0.0;   // J/cm^2
    double qmax_ref = 0.0;      // W/cm^2
    double qload_ref = 0.0;   // J/cm^2
};


//units notes:
// Rn in meters
//deltaC in radians NOT DEGREES 
//Lrun in Meters

//runs fay riddell + sutton for heating (Fay for M>5, sutton from 1.2-5)
//then applies ref temp method from class
HeatingData GetHeating(const Trajectory& trajectory, double Rn, double deltaC, double x, VehicleType vehicleType);

