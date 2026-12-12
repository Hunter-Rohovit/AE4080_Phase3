#include <cmath>
#include "Equilflow.h"
constexpr double PI = 3.14159265358979323846;

double calculate_Cone_CA(double CP_max, double alpha){
    double term1 = 0.320449 * cos(alpha) * cos(alpha);
    double term2 = 0.42452 * sin(alpha) *sin(alpha);
    double CA = CP_max * (term1 + term2);
    return CA;
}

double calculate_Cone_CN(double CP_max, double alpha){
    double CN = 0.849048 * CP_max * cos(alpha) * sin(alpha);
    return CN;
}

double calculate_Cone_CL(double CP_max, double alpha){
    double CA = calculate_Cone_CA(CP_max, alpha);
    double CN = calculate_Cone_CN(CP_max, alpha);

    double CL = CN * cos(alpha) - CA * sin(alpha);
    return CL;
}

double calculate_Cone_CD(double CP_max, double alpha){
    double CA = calculate_Cone_CA(CP_max, alpha);
    double CN = calculate_Cone_CN(CP_max, alpha);

    double CD = CA * cos(alpha) + CN * sin(alpha);
    return CD;
}

// Defined Geometric Parameters for Bi-parabolic Conoid
constexpr double delta_c1 = 30.0 * PI / 180.0; // rad, deflection angle
constexpr double c = 1.2; // m, scale factor
constexpr double L = 1.75; // m, length

// Calculate helper variables
const double m = sqrt((L / c) * sin(2 * delta_c1));
const double A = ((1 + m*m) * atan(m) - m) / pow(m,3);

double calculate_Conoid_CL(double CP_max, double alpha){

    //Calculate CL
    double term1 = pow(cos(delta_c1),2) * (pow(cos(alpha),2) - pow(sin(delta_c1),2));
    double term2 = pow(cos(alpha),2) * (pow(cos(delta_c1),2) - pow(sin(delta_c1),2));
    double CL = 1.5 * CP_max * A * sin(alpha) * (term1 + term2);
    return CL;  
}

double calculate_Conoid_CD(double CP_max, double alpha){

    //Calculate CD
    double term1 = pow(sin(delta_c1),2) * pow(cos(alpha),2);
    double term2 = 3*pow(cos(delta_c1),2) * pow(sin(alpha),2); 
    double CD = 1.5 * CP_max * A * cos(alpha) * (term1 + term2);
    return CD;  
    
}

//Use Equilfow library to calculate post normal shock density for M >5
//For M<5 assume CPG, and use CPG shock relations
//Calculate epsilon = rho1 / rho2
//Get Cpmax from 2 - epsilon

//Using 9 species earth model
EquilFlow air9("E9");

double calculate_CPmax(double P_inf, double T_inf, double U_inf){

    //Calculate speed of sound and mach number
    double a = sqrt(1.4 * 287.05 * T_inf);
    double M = U_inf / a;

    //If Mach number is > 5, assume chemically reacting gas
    //Use Equilflow library to get post shock properties 
    if(M>5){
        //get post normal shock properties
        air9.NormalShock(P_inf, T_inf, U_inf);

        //calculate density ratio using post shock velocity
        double epsilon = air9.mix.U2 / U_inf; 

        //Calculate CPmax
        double CPmax = 2 - epsilon;
        return CPmax;
    }
    else if(M>1){
        //If Mach number < 5, assume CPG
        double gamma = 1.4; //air assuming CPG
        //numerator and denominator for density ratio calculation
        double numerator = 2 + (gamma - 1) * M * M;
        double denominator = (gamma + 1) * M * M;

        //calcualte epsilon using density ratio 
        double epsilon = numerator / denominator;

        //Calculate CPmax
        double CPmax = 2 - epsilon;
        return CPmax;

    }
       return 1.0;

}



