#ifndef AERODYNAMICS_H
#define AERODYNAMICS_H

#include "standardAtmosphere.h"

enum class VehicleType {
    Cone,
    Conoid
};

double calculate_Cone_CA(double CP_max, double alpha);
double calculate_Cone_CN(double CP_max, double alpha);
double calculate_Cone_CL(double CP_max, double alpha);
double calculate_Cone_CD(double CP_max, double alpha);
double calculate_Conoid_CL(double CP_max, double alpha);
double calculate_Conoid_CD(double CP_max, double alpha);
double calculate_CPmax(double P_inf, double T_inf, double U_inf);


//Structure to store post normal shock properties
struct NormalShockCPG {
    double P2_CPG; //Post shock pressure, Pa
    double T2_CPG; //Post shock temperature, K
    double rho2_CPG; //Post shock density, kg/m^3
    double h2_CPG; //Post shock enthalpy, KJ/kg
    double u2_CPG; //Post shock velocity
    double a2_CPG; //Post shock speed of sound
    double M2_CPG; //Post shock mach number
};

//Function to calculate post normal shock properties
NormalShockCPG getNormalShockCPG(AtmosProperties atmosphere, double Mach);

double calculateBeta(double delta, double gamma, double Mach);


//Structure to store post oblique shock properties
struct ObliqueShockCPG {
    double P2_CPG; //Post shock pressure, Pa
    double T2_CPG; //Post shock temperature, K
    double rho2_CPG; //Post shock density, kg/m^3
    double h2_CPG; //Post shock enthalpy, KJ/kg
    double u2_CPG; //Post shock velocity, m/s
    double beta_CPG; //shock angle
    double a2_CPG; //Post shock speed of sound, m/s
    double M2_CPG; //Post shock mach number
};

ObliqueShockCPG getObliqueShockCPG(AtmosProperties atmosphere, double Mach, double delta);


#endif