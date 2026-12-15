#include <iostream>
#include <cmath>
#include <filesystem>
#include "Aerodynamics.h"
#include "trajectory.h"
#include "Heating.h"
#include "Tools.h"
#include "standardAtmosphere.h"

const double PI = 3.14159265;

int main() {

    //Baseline entry conditions
    double h0 = 120000.0; // m
    double V0 = 7823.9;// m/s
    double gamma = -5.0 * PI / 180.0;
    double mass = 500.0;// kg
    double dt = 0.5;// s

    State X0 = {V0, gamma, h0};

    // Cone geometry
    double a = 1.5;
    double b = 1.0;
    double Aref_cone = PI * a * b;
    double Rn_cone = 0.1;
    double alpha_cone = 0.0;
    double deltaC_cone = 40.6 * PI / 180.0;

    // Conoid geometry
    double SF = 1.2;
    double deltaC_conoid = 30.0 * PI / 180.0;
    double Aref_conoid = (4.0 / 3.0) * SF * SF * std::pow(1.123812 / std::cos(deltaC_conoid), 3);
    double Rn_conoid = 1.5;
    double alpha_conoid = 18.0 * PI / 180.0;

    //Reference location
    double x = 0.875;

    // 1. Standard Atmosphere Model at 60km
    AtmosProperties atm = getAtmosphere(60.0);

    std::cout << "\nAtmospheric properties at 60 km:" << std::endl;
    std::cout << "Temperature: " << atm.T << " K" << std::endl;
    std::cout << "Pressure: " << atm.P << " Pa" << std::endl;
    std::cout << "Density: " << atm.rho << " kg/m^3" << std::endl;


    // 2. Calculate Baseline Trajectories
    Trajectory cone = CalculateTrajectory(X0, dt, mass, Aref_cone, alpha_cone, VehicleType::Cone);
    Trajectory conoid = CalculateTrajectory(X0, dt, mass, Aref_conoid,alpha_conoid, VehicleType::Conoid);

    // Create output folders
    std::filesystem::create_directories("BaselineTrajectoriesTEST");
    std::filesystem::create_directories("BaselineHeatingDataTEST");

    // Export baseline trajectories
    ExportTrajectory(cone,"BaselineTrajectoriesTEST/cone_gamma-5deg_V7.8239kms_alpha0.0deg_trajectory.csv");
    ExportTrajectory(conoid,"BaselineTrajectoriesTEST/conoid_gamma-5deg_V7.8239kms_alpha18.0deg_trajectory.csv");


    // 3. Calculate baseline heating profiles
    HeatingData coneHeating = GetHeating(cone, Rn_cone, deltaC_cone,x, VehicleType::Cone);
    HeatingData conoidHeating = GetHeating(conoid, Rn_conoid, deltaC_conoid,x, VehicleType::Conoid);

    // Print cone heating results
    std::cout << "\nCone heating results:" << std::endl;
    std::cout << "Peak stagnation heat flux: "<< coneHeating.qmax_stag << " W/cm^2\n";
    std::cout << "Stagnation heat load: "<< coneHeating.qload_stag << " J/cm^2\n";
    std::cout << "Peak reference heat flux: "<< coneHeating.qmax_ref << " W/cm^2\n";
    std::cout << "Reference heat load: "<< coneHeating.qload_ref << " J/cm^2\n";

    // Print conoid heating results
    std::cout << "\nConoid heating results:" << std::endl;
    std::cout << "Peak stagnation heat flux: "<< conoidHeating.qmax_stag << " W/cm^2\n";
    std::cout << "Stagnation heat load: "<< conoidHeating.qload_stag << " J/cm^2\n";
    std::cout << "Peak reference heat flux: "<< conoidHeating.qmax_ref << " W/cm^2\n";
    std::cout << "Reference heat load: "<< conoidHeating.qload_ref << " J/cm^2\n";

    // Export heating profiles
    ExportHeating(coneHeating,"BaselineHeatingDataTEST/cone_baseline_heating.csv");
    ExportHeating(conoidHeating,"BaselineHeatingDataTEST/conoid_baseline_heating.csv");


    // 4. Output Heating Data In Form Required For PESST
    ExportPESST(cone, coneHeating,"BaselineHeatingDataTEST/cone_baseline_PESST_stag.txt",true);
    ExportPESST(cone, coneHeating,"BaselineHeatingDataTEST/cone_baseline_PESST_ref.txt",false);
    ExportPESST(conoid, conoidHeating,"BaselineHeatingDataTEST/conoid_baseline_PESST_stag.txt",true);
    ExportPESST(conoid, conoidHeating,"BaselineHeatingDataTEST/conoid_baseline_PESST_ref.txt",false);

    return 0;
}