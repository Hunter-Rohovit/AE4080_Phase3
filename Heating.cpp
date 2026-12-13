#include "Heating.h"
#include "standardAtmosphere.h"
#include "EquilFlow.h"
#include "Aerodynamics.h"
#include <cmath>
#include <stdexcept>
EquilFlow gas("E9");


//declaring universals up front. i think adding const saves computing power
const double Wm2_to_Wcm2 = 1e-4; //conversion factor
const double kearth = 1.74153e-4; // for sutton graves, from slides, gives watts per meter squared
const double hw = 1004.5 * 300.0;   // J/kg
const double ReCrit = 5e5;
const double Tw = 300;
const double Rbar = 8314; //  j/kmol h 
const double R_air_w = 287.05;// J/(kg*K) at cold wall 
const double mu_w = 1.716e-5 * pow(Tw / 273.15, 1.5) * (273.15 + 110.4) / (Tw + 110.4);  // Pa*s, sutherlands law

//Number of time steps between heating calculations
const int modulo = 10;


////////////////////////////////////////////////////////////////
//Elliptic Cone Nodal Data
//Axial coordinates (m)
const double cone_x[] = {
    0.151900, 0.224541, 0.297180, 0.369818,
    0.442456, 0.515095, 0.587733, 0.660372,
    0.733011, 0.805651, 0.878290, 0.950929,
    1.023568, 1.096207, 1.168846, 1.241485,
    1.314123, 1.386762, 1.459401, 1.532041,
    1.604680, 1.677319, 1.750000
};
//Running length excluding nose (m)
const double cone_s[] = {
    0.00000, 0.09567, 0.19134, 0.28701,
    0.38269, 0.47836, 0.57403, 0.66970,
    0.76537, 0.86104, 0.95671, 1.05238,
    1.14805, 1.24373, 1.33940, 1.43507,
    1.53074, 1.62641, 1.72208, 1.81775,
    1.91343, 2.00910, 2.10480
};

////////////////////////////////////////////////////////////////
//Bi-Parabolic Conoid Nodal Data
//Axial coordinates (m)
const double conoid_x[] = {
    0.000000, 0.083333, 0.166667, 0.250000,
    0.333333, 0.416667, 0.500000, 0.583333,
    0.666667, 0.750000, 0.833333, 0.916667,
    1.000000, 1.083333, 1.166667, 1.250000,
    1.333333, 1.416667, 1.500000, 1.583333,
    1.666667, 1.750000
};
//Running length (m)
const double conoid_s[] = {
    0.00000, 0.09623, 0.19245, 0.28868,
    0.38490, 0.48113, 0.57735, 0.67358,
    0.76980, 0.86603, 0.96225, 1.05848,
    1.15470, 1.25093, 1.34715, 1.44338,
    1.53960, 1.63583, 1.73205, 1.82828,
    1.92450, 2.01599
};

//Function to get running length (s) from the data above
//Inputs are the axial distance X, and vehicle type
//Linearly interpolates between data 
static double getRunningLength(double x, VehicleType vehicleType){

    const double* x_data;
    const double* s_data;
    int N;
    double s_nose = 0.0;

    //Select nodal data based on vehicle type
    if(vehicleType == VehicleType::Cone){
        x_data = cone_x;
        s_data = cone_s;
        N = sizeof(cone_x)/sizeof(cone_x[0]);

        //Add nose running length (circular arc approximation)
        s_nose = 0.1 * (90.0 - 40.6) * 3.14159265 / 180.0;
    }
    else{
        x_data = conoid_x;
        s_data = conoid_s;
        N = sizeof(conoid_x)/sizeof(conoid_x[0]);
    }

    //Find nodes surrounding the desired axial location
    for(int i = 0; i < N-1; i++){

        if(x >= x_data[i] && x <= x_data[i+1]){
            //Linearly interpolate running length
            double s = s_data[i] +(x-x_data[i])/(x_data[i+1]-x_data[i]) * (s_data[i+1]-s_data[i]);

            return s + s_nose;
        }
    }
    //Return NaN if x is outside nodal data
    return NAN;
}

/////////////////////////////////////////////////
/////////////////////////////////////////////////
/////////////////////////////////////////////////
// FUNCTIONS TO CALCULATE HEATING 

//Sutton Graves Stagnation Point Heating
static double suttonGraves(double rho_inf, double Vinf, double Rn) {
	double qstag = kearth * sqrt(rho_inf / Rn) * pow(Vinf, 3);
	return qstag;
}

static double getDuDx(double Rn, double p_e, double p_inf, double rho_e) {
	double dudx = (1 / Rn) * sqrt(2.0 * (p_e - p_inf) /rho_e); //Eq 87
	return dudx;
}

//Fay-Riddell Correlation
static double FayRiddell(double Pr_e, double rho_e, double mu_e,double h0, double p_e, double hw, double dudx) {
	//eq 85
	double rho_w = p_e / (R_air_w * Tw);
	double q = 0.76*pow(Pr_e, -0.6) * pow(rho_e * mu_e, 0.4) * pow(rho_w * mu_w, 0.1) * sqrt(dudx) * (h0 - hw); //fay riddell per eq 85
	//lewis term neglected 

	return q;
}
static double getStagHeating(const Trajectory& trajectory, double Rn, AtmosProperties atm, int i) {
	double V = trajectory.V[i];//m/s
	double alt_km = trajectory.h[i] / 1000.0; // km, ALTITUDE, h is confusing me lol

	double T_inf = atm.T;//k
	double P_inf = atm.P;//pa
	double rho_inf = atm.rho;//kg/m3
	double Mach = V / atm.a;//machnumber

	double q = 0;//at low mach, q  = 0
	if (Mach > 5) {
		gas.NormalShock(P_inf, T_inf, V);

		double rho2 = gas.mix.rho;//kg/m3
		double P2 = gas.mix.P;//pa
		double h2 = gas.mix.h * 1000.0;//to j/kg
		double U2 = gas.mix.U2;// m/s
		double mu2 = gas.mix.mu; //pa s
		double Pr2 = gas.mix.Pr;// prandtl

		double h0 = h2 + 0.5 * U2 * U2;//from notes
		double p_e = P2 + 0.5 * rho2 * U2 * U2;//stag P assuming low Velocity at point

		double dudx = getDuDx(Rn, p_e, P_inf, rho2);
		q = FayRiddell(Pr2, rho2, mu2, h0, p_e, hw, dudx);
	}
	else if(Mach >1.2) {
		q = suttonGraves(rho_inf, V, Rn);
	}

	return q;
}
static double getTstar(double Te, double Me) {
	double Tstar = Te * (1 + 0.032 * pow(Me, 2) + 0.58 * (Tw / Te - 1));
		return Tstar;
}


//Function for calculating heat flux using Reference Temperature Method
//For M > 5, Equilflow library is used to find post shock properties
// For M < 5, CPG relations are used to ifnd post shock properties
// At low enough mach numbers we don't get an attached oblique shock solution
// We stop calculating heat flux as soon as there is no attached oblique shock solution

static double getRefHeating(const Trajectory& trajectory, double deltaC, 
							double s, AtmosProperties atm, int i) {

    double V = trajectory.V[i]; //m/s
    double Mach = V / atm.a;

    //Initialize downstream edge properties
    double R_e;
    double gamma;
    double U2;
    double rho2;
    double P2;
    double h2;
    double Te;
    double Pr2;
    double cp;

    //Determine if CPG assumption is being used
    bool CPG = Mach <= 5.0;

    ////////////////////////////////////////////////////////////////
    //Calculate Post Shock Properties
    ////////////////////////////////////////////////////////////////

    if (Mach > 5.0) {
        //Use EquilFlow for chemically reacting gas
        gas.ObliqueShock(atm.P, atm.T, V, deltaC * 180.0 / 3.1415926, 0.0);

        //Get downstream edge properties
        R_e = Rbar / gas.mix.MW; //J/kg-K
        gamma = gas.mix.gamma;
        U2 = gas.mix.U2; //m/s
        rho2 = gas.mix.rho; //kg/m3
        P2 = gas.mix.P; //Pa
        h2 = gas.mix.h * 1000.0; //J/kg
        Te = gas.mix.T; //K
        Pr2 = gas.mix.Pr;
        cp = gas.mix.Cp * 1000.0; //J/kg-K
    }
    else if (Mach > 1.0) {

        //Use CPG oblique shock relations
        ObliqueShockCPG shock = getObliqueShockCPG(atm, Mach, deltaC * 180.0 / 3.1415926);

        //Cut off heating if no attached shock solution exists
        if (!std::isfinite(shock.beta_CPG)) {
            return 0.0;
        }
        //CPG constants
        R_e = 287.0; //J/kg-K
        gamma = 1.4;
        cp = gamma * R_e / (gamma - 1.0);

        //Get downstream edge properties
        U2 = shock.u2_CPG; //m/s
        rho2 = shock.rho2_CPG; //kg/m3
        P2 = shock.P2_CPG; //Pa
        h2 = shock.h2_CPG * 1000.0; //J/kg
        Te = shock.T2_CPG; //K

        //Use EquilFlow to obtain edge transport properties
        gas.Composition(1, Te, P2);

        double mu2 = gas.mix.mu;
        double kf2 = gas.mix.kf;

        //Calculate edge Prandtl number assuming CPG
        Pr2 = mu2 * cp / kf2;
    }

    else {
        //No oblique shock solution for subsonic flow
        return 0.0;
    }

    ////////////////////////////////////////////////////////////////
    //Reference Temperature Method
    ////////////////////////////////////////////////////////////////

    //Calculate edge speed of sound and Mach number
    double ae = sqrt(gamma * R_e * Te);
    double Me = U2 / ae;

    //Calculate reference temperature
    double Tstar = getTstar(Te, Me);

    //Use EquilFlow to get reference transport properties
    gas.Composition(1, Tstar, P2);

    double kf_star = gas.mix.kf;
    double mu_star = gas.mix.mu;

    //Calculate reference density and specific heat
    double rho_star;
    double cp_star;

    if (CPG) {
        rho_star = P2 / (R_e * Tstar);
        cp_star = cp;
    }
    else {
        rho_star = gas.mix.rho;
        cp_star = gas.mix.Cp * 1000.0;
    }

    //Calculate reference Reynolds and Prandtl numbers
    double Re_star_x = rho_star * U2 * s / mu_star;
    double Pr_star = mu_star * cp_star / kf_star;

    //Initialize heating parameters
    double mf = 0;
    double r = 0;
    double C_h = 0;

    //Turbulent boundary layer
    if (Re_star_x > ReCrit) {
        mf = sqrt(2);
        r = pow(Pr2, 1.0 / 3.0);

        C_h = 0.0296 / pow(Re_star_x, 0.2)
              * pow(Pr_star, -2.0 / 3.0) * mf;
    }

    //Laminar boundary layer
    else {
        mf = sqrt(3);
        r = sqrt(Pr2);

        C_h = 0.332 / sqrt(Re_star_x)
              * pow(Pr_star, -2.0 / 3.0) * mf;
    }

    //Calculate recovery enthalpy
    double Hr = h2 + r * pow(U2, 2) / 2.0;

    //Calculate reference temperature heating
    double qrefx = rho2 * U2 * C_h * (Hr - hw);

    return qrefx;
}


HeatingData GetHeating(const Trajectory& trajectory, double Rn,
                       double deltaC, double x, VehicleType vehicleType){

    HeatingData result{};

    //Calculate surface running length
    double s = getRunningLength(x, vehicleType);

    //Check that running length is valid
    if(!std::isfinite(s) || s <= 0.0){
        throw std::invalid_argument("Invalid reference heating location or running length");
    }

    for(int i = 0; i < trajectory.t.size(); i++){

        //Get freestream atmospheric properties
        double alt_km = trajectory.h[i] / 1000.0;
        AtmosProperties atm = getAtmosphere(alt_km);

        double qstag_i = 0.0;
		double qref_i = 0.0;

		if(i % modulo == 0 || i == trajectory.t.size()-1){
			qstag_i = getStagHeating(trajectory, Rn, atm, i);
			qref_i = getRefHeating(trajectory, deltaC, s, atm, i);
		}
		else{
			//Use heating from previous time step
			//Convert back from W/cm^2 to W/m^2
			qstag_i = result.qstag[i-1] / Wm2_to_Wcm2;
			qref_i = result.qref[i-1] / Wm2_to_Wcm2;
		}

        //Convert heat flux to W/cm^2
        double qs_cm = qstag_i * Wm2_to_Wcm2;
        double qr_cm = qref_i * Wm2_to_Wcm2;

        //Store results
        result.t.push_back(trajectory.t[i]);
        result.qstag.push_back(qs_cm);
        result.qref.push_back(qr_cm);

        //Update peak heat fluxes
        if(qs_cm > result.qmax_stag){
            result.qmax_stag = qs_cm;
        }

        if(qr_cm > result.qmax_ref){
            result.qmax_ref = qr_cm;
        }

        //Integrate heat loads
        if(i > 0){

            double dt = result.t[i] - result.t[i-1];

            result.qload_stag += dt/2.0 * (result.qstag[i] + result.qstag[i-1]);
			result.qload_ref += dt/2.0 * (result.qref[i] + result.qref[i-1]);	
        }
    }

    return result;
}