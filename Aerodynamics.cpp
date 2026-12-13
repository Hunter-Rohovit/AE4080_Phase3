#include <cmath>
#include "Equilflow.h"
#include "standardAtmosphere.h"
#include "Aerodynamics.h"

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


////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////
// CPG Shock Calculations////////////////////////////

NormalShockCPG getNormalShockCPG(AtmosProperties atmosphere, double Mach){
    
    //Get atmospheric properties at altitude and mach number
    double P1 = atmosphere.P;
    double T1 = atmosphere.T;
    double rho1 = atmosphere.rho;
    double a = atmosphere.a;

    //initialize post shock properties
    double P2; //static pressure
    double T2; //static temperature
    double rho2; //static density
    double u2; //velocity
    double h2; //enthalpy

    // CPG constants
    double gamma = 1.4;
    double R = 287.0; // J/kg-K
    double cp = gamma * R / (gamma - 1.0); // J/kg-K

    //Use Normal Shock Relations to find P2, rho2, T2
    P2 = P1*(1+2*gamma/(gamma+1)*(Mach*Mach-1));
    rho2 = rho1* (gamma+1)*Mach*Mach / ((gamma-1)*Mach*Mach+2);
    T2 = T1*(P2/P1)/(rho2/rho1);

    //Find u2
    double u1 = a*Mach;
    u2 = u1*(rho1/rho2);

    //Find h2
    h2 = cp*T2;

    NormalShockCPG propertiesCPG;
    //return calculated air properties
    propertiesCPG.P2_CPG = P2;
    propertiesCPG.T2_CPG = T2;
    propertiesCPG.rho2_CPG = rho2;
    propertiesCPG.h2_CPG = h2/1000;
    propertiesCPG.u2_CPG = u2;

    return propertiesCPG;

}

double calculateBeta(double delta, double gamma, double Mach){

    //Convert delta to radians
    delta = delta * PI / 180.0;

    //Calculate minimum shock angle (Mach angle)
    double beta_low = asin(1.0/Mach);

    //Calculate shock angle at maximum deflection
    double M2 = Mach*Mach; //Mach Number ^2 
    double M4 = M2*M2; //Mach Number ^4

    double term1 = (gamma+1.0)*M2/4.0 - 1.0;

    double term2 = sqrt((gamma+1.0) * ((gamma+1.0)*M4/16.0
                    + (gamma-1.0)*M2/2.0 + 1.0));

    double sin2_beta_max = (term1+term2)/(gamma*M2);

    double beta_high = asin(sqrt(sin2_beta_max));

    //Calculate normal Mach number at maximum deflection
    double M1N_max = Mach*sin(beta_high);

    //Calculate density ratio at maximum deflection
    double eps_max = ((gamma-1.0)*M1N_max*M1N_max+2.0)
                    /((gamma+1.0)*M1N_max*M1N_max);

    //Use equation 23 to calculate maximum deflection angle
    double delta_max = beta_high - atan(eps_max*tan(beta_high));

    //Check if attached oblique shock solution exists
    if(delta > delta_max){
        return NAN;
    }

    //Zero deflection corresponds to Mach angle
    if(delta == 0.0){
        return beta_low; 
    }

    //Begin bisection iteration for weak shock solution
    for(int i = 0; i<100; i++){

        double beta_guess = 0.5*(beta_low+beta_high);

        //Calculate normal component of Mach number
        double M1N = Mach*sin(beta_guess);

        //Calculate density ratio using CPG relations
        double eps = ((gamma-1.0)*M1N*M1N+2.0)/((gamma+1.0)*M1N*M1N);

        //Use equation 23 to calculate deflection angle
        double delta_guess = beta_guess - atan(eps*tan(beta_guess));

        //Calculate residual
        double f_guess = delta_guess - delta;

        //Check convergence
        if(std::abs(f_guess) < 1e-10){
            return beta_guess;
        }

        //Adjust bisection bounds
        if(f_guess < 0.0){
            beta_low = beta_guess;
        }
        else{
            beta_high = beta_guess;
        }
    }

    //Return NaN if solution could not converge
    return std::numeric_limits<double>::quiet_NaN();
}


ObliqueShockCPG getObliqueShockCPG(AtmosProperties atmosphere, double Mach, double delta){

    double P1 = atmosphere.P;
    double T1 = atmosphere.T;
    double rho1 = atmosphere.rho;
    double a = atmosphere.a;

    //initialize post shock properties
    double P2; //static pressure
    double T2; //static temperature
    double rho2; //static density
    double u2; //velocity
    double h2; //enthalpy

    // CPG constants
    double gamma = 1.4;
    double R = 287.0; // J/kg-K
    double cp = gamma * R / (gamma - 1.0); // J/kg-K

    //Calculate Beta
    double beta = calculateBeta(delta, gamma, Mach);

    //Determine Normal Component
    double M1N = Mach*sin(beta);


    //Use Normal Shock Relations to find P2, rho2, T2
    P2 = P1*(1+2*gamma/(gamma+1)*(M1N*M1N-1));
    rho2 = rho1* (gamma+1)*M1N*M1N / ((gamma-1)*M1N*M1N+2);
    T2 = T1*(P2/P1)/(rho2/rho1);

    //Find u2
    double u1 = a*Mach;
    double u1n = u1*sin(beta);
    double u1t = u1*cos(beta);
    double u2n = u1n*(rho1/rho2);
    double u2t = u1t;
    u2 = sqrt(u2n*u2n+u2t*u2t);

    //Find h2
    h2 = cp*T2;

    ObliqueShockCPG propertiesCPG;
    //return calculated air properties
    propertiesCPG.P2_CPG = P2;
    propertiesCPG.T2_CPG = T2;
    propertiesCPG.rho2_CPG = rho2;
    propertiesCPG.h2_CPG = h2/1000;
    propertiesCPG.u2_CPG = u2;
    propertiesCPG.beta_CPG = beta*180.0/PI;

    return propertiesCPG;
}