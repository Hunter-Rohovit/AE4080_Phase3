#pragma once

#include <string>
#include <vector>

#include "trajectory.h"
#include "Aerodynamics.h"
#include "Heating.h"

void ExportTrajectory(const Trajectory& trajectory,const std::string& filename);
void ExportHeating(const HeatingData& heatingData,const std::string& filename);
void ExportPESST(const Trajectory& trajectory,const HeatingData& heatingData,
                 const std::string& filename,bool stagnation);
Trajectory LoadTrajectory(const std::string& filename);
int skipCounter(const Trajectory& trajectory);
void SweepTrajs(std::string name, std::vector<double> alphas_deg_vec, double mass, double Aref, VehicleType type, const std::string& outputFolder);
void SweepHeating(const std::string& outputFolder,const std::string& folder);