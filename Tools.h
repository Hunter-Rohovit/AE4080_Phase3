#pragma once

#include <string>
#include <vector>

#include "trajectory.h"
#include "Aerodynamics.h"
#include "Heating.h"

struct Vehicle {
    std::string name;
    VehicleType type;
    double mass;
    double Aref;
    std::vector<double> alphas_deg;
};
void ExportTrajectory(const Trajectory& trajectory,const std::string& filename);
void ExportHeating(const HeatingData& heatingData,const std::string& filename);
void ExportPESST(const Trajectory& trajectory,const HeatingData& heatingData,
                 const std::string& filename,bool stagnation);
Trajectory LoadTrajectory(const std::string& filename);
int skipCounter(const Trajectory& trajectory);
void SweepTrajs(const std::vector<Vehicle>& vehicles,const std::string& outputFolder);
void SweepHeating(const std::string& outputFolder,const std::string& folder);