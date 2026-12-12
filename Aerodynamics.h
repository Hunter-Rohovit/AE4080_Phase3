#ifndef AERODYNAMICS_H
#define AERODYNAMICS_H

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

#endif