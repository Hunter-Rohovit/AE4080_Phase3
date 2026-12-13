#include "trajectory.h"
#include "StandardAtmosphere.h"
#include <cmath>
#include "Aerodynamics.h"
#include <iostream> 
// Earth Constants
const double Re = 6371000.0; // Earth radius [m]
const double mu = 3.986004418e14;  // Gravitational parameter [m^3/s^2]
const double tMax = 5000.0;
const double hMax = 150000.0;

const int CpMaxInterval = 20.0; //intenionally delaying updates for time. 10 is 5 seconds


//3-DOF Equations of Motion
//Plugs velocity, flight path angle, and altitude into planar Equations of Motion
//returns time derivatives of each state to be used in RK4 function
State TrajectoryEOM(const State &X, double m, double Aref, double CL, double CD){

    //Get state variables from state vector X
    double V = X.V;
    double Y = X.Y;
    double h = X.h;

    //Ballistic Coefficient
    double B = m / (CD * Aref);

    //Get freestream air density from standard atmosphere library (created in phase 1)
    AtmosProperties atmos_properties = getAtmosphere(h / 1000.0);
    double rho_inf = atmos_properties.rho; //kg/m^3

    //Calculate local graivational acceleration
    double g = mu / ((Re + h) * (Re + h));

    //Calculate state derivatives at one time step
    double V_dot = - rho_inf * V * V / (2 * B) - g * sin(Y); //K1
    double Y_dot = V*cos(Y) / (Re + h)+rho_inf * V / (2 * B) * CL / CD - g*cos(Y) / V; //L1
    double h_dot = V * sin(Y); //M1

    return State{V_dot, Y_dot, h_dot};

}

//Computes one step of RK4 integration
State RK4(const State &X, double dt, double m, double Aref, double CL, double CD){
    
    //Get state variables from state vector X
    double V = X.V;
    double Y = X.Y;
    double h = X.h;

    //Get State derivatives from equations of motion
    //K = dV/dt, L = dY/dt, M = dh/dt
    auto [K1, L1, M1] = TrajectoryEOM(X, m, Aref, CL, CD);

    double V2 = V + dt / 2.0 * K1;
    double Y2 = Y + dt / 2.0 * L1;
    double h2 = h + dt / 2.0 * M1;

    //Update state estimate using first set of derivatives
    State X2 = {V2, Y2, h2};

    auto [K2, L2, M2] = TrajectoryEOM(X2, m, Aref, CL, CD);

    double V3 = V + dt / 2.0 * K2;
    double Y3 = Y + dt / 2.0 * L2;
    double h3 = h + dt / 2.0 * M2;
    State X3 = {V3, Y3, h3};

    auto [K3, L3, M3] = TrajectoryEOM(X3, m, Aref, CL, CD);
    
    double V4 = V + dt * K3;
    double Y4 = Y + dt * L3;
    double h4 = h + dt * M3;
    State X4 = {V4, Y4, h4};

    auto [K4, L4, M4] = TrajectoryEOM(X4, m, Aref, CL, CD);

    //Calculate the updated state variables using a weighted average
    //of the four sets of derivatives according to the RK4 method
    double V1 = V + dt * (1/6.0) * (K1 + 2*K2 + 2*K3 + K4);
    double Y1 = Y + dt * (1/6.0) * (L1 + 2*L2 + 2*L3 + L4);
    double h1 = h + dt * (1/6.0) * (M1 + 2*M2 + 2*M3 + M4);

    return State{V1, Y1, h1};

}

//Function to numerically integrate planar equations of motion using RK4
Trajectory CalculateTrajectory(const State &X0, double dt, double m, 
                               double Aref, double alpha, VehicleType vehicle){

    // Initialize state variables and time
    State X = X0;
    double t = 0.0;

    // Initialize structure to store trajectory history
    Trajectory trajectory; 

    // append initial conditions
    trajectory.t.push_back(t);
    trajectory.V.push_back(X.V);
    trajectory.Y.push_back(X.Y);
    trajectory.h.push_back(X.h);

    // Repeat until the vehicle reaches ground level
    int step = 0;
    double CPmax = 0.0;
    while ((X.h > 0.0 && t < tMax)){ //tmax check is to stop the vehicle from orbiting for a hella long time if aoa is too shallow
        
        //Get freestream properties
        AtmosProperties freestream = getAtmosphere(X.h / 1000.0);
        double P_inf = freestream.P;
        double T_inf = freestream.T;
        double U_inf = X.V;

        //Calculate CL, CD
        if (step % CpMaxInterval == 0) { //Only update Cpmax after a given interval
            CPmax = calculate_CPmax(P_inf, T_inf, U_inf); 
        }
        step++;
        double CL;
        double CD;

        //Calculate CL and CD bsed on what vehicle is being used
        switch (vehicle) {
        case VehicleType::Cone:
            CL = calculate_Cone_CL(CPmax, alpha);
            CD = calculate_Cone_CD(CPmax, alpha);
            if (CL / CD > 0.15) {
                std::cout << "L over D error, cone not ballistic" << t << " s" << std::endl;
                return trajectory;
            }
            break;

        case VehicleType::Conoid:
            CL = calculate_Conoid_CL(CPmax, alpha);
            CD = calculate_Conoid_CD(CPmax, alpha);
            if (CL / CD <0.3) {
                std::cout << "L over D error, conoid not skipping" << t << " s" << std::endl;
                return trajectory;
            }
            break;}

        // Compute one step of RK4 integration
        X = RK4(X, dt, m, Aref, CL, CD);
        t = t + dt;

        //makes sure starting altitude isn't too high for standard atmosphere
        if (X.h > hMax) {                        
            std::cout << "altitude too high (over 150km) at t = " << t << " s" << std::endl;
            break;                                           
        }

        // append velocity, flight path angle, and height at current time stamp
        trajectory.t.push_back(t);
        trajectory.V.push_back(X.V);
        trajectory.Y.push_back(X.Y);
        trajectory.h.push_back(X.h);

    }
    return trajectory;
}


