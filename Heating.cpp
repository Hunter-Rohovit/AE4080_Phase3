#include "Heating.h"
#include "standardAtmosphere.h"
#include "EquilFlow.h"
#include <cmath>
EquilFlow gas("E9");


//declaring universals up front. i think adding const saves computing power
const double Wm2_to_Wcm2 = 1e-4; //conversion factor
const double kearth = 1.74153e-4; // for sutton graves, from slides, gives watts per meter squared
const double hw = 1004.5 * 300.0;   // J/kg
const double ReCrit = 5e5;
const double Tw = 300;
const double Rbar = 8314; //  j/kmol h 
<<<<<<< HEAD
const double R_air_w = 287.05;// J/(kg*K) at cold wall 
const double mu_w = 1.716e-5 * pow(Tw / 273.15, 1.5) * (273.15 + 110.4) / (Tw + 110.4);  // Pa*s, sutherlands law
=======
>>>>>>> 7ca8256611fc966a02d620629cac94859a5c6e27

static double suttonGraves(double rho_inf, double Vinf, double Rn) {
	double qstag = kearth * sqrt(rho_inf / Rn) * pow(Vinf, 3);
	return qstag;
}

static double getDuDx(double Rn, double p_e, double p_inf, double rho_e) {
	double dudx = (1 / Rn) * sqrt(2.0 * (p_e - p_inf) /rho_e); //Eq 87
	return dudx;
}

static double FayRiddell(double Pr_e, double rho_e, double mu_e,double h0, double p_e, double hw, double dudx) {
	//eq 85
<<<<<<< HEAD

	
=======
	const double Tw = 300.0;// K, cold wall condition
	const double R_air_w = 287.05;// J/(kg*K) at cold wall 
	const double mu_w = 1.716e-5 * pow(Tw / 273.15, 1.5) * (273.15 + 110.4) / (Tw + 110.4);  // Pa*s
>>>>>>> 7ca8256611fc966a02d620629cac94859a5c6e27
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
static double getRefHeating(const Trajectory& trajectory, double deltaC, double s, AtmosProperties atm, int i) {
	
	double V = trajectory.V[i];//m/s
	double alt_km = trajectory.h[i] / 1000.0; // km, ALTITUDE, h is confusing me lol
	double Mach = V / atm.a;//machnumber
	double qrefx = 0;
	if (Mach > 5.0) {
		gas.ObliqueShock(atm.P, atm.T, V, deltaC * 180.0 / 3.1415926, 0.0); 
		
		double R_e = Rbar / gas.mix.MW;//  j/kg k
		double ae = sqrt(gas.mix.gamma * R_e * gas.mix.T);// m/s, for getting mach

		double U2 = gas.mix.U2;// m/s
		double Me = U2 / ae; //mach_edge

		//just pulling everything again, may not need it all
		double rho2 = gas.mix.rho;//kg/m3
		double P2 = gas.mix.P;//pa
		double h2 = gas.mix.h * 1000.0;//to j/kg

		double mu2 = gas.mix.mu; //pa s
		double Pr2 = gas.mix.Pr;// prandtl
		double Te = gas.mix.T;// Kelvin
		double Tstar = getTstar(Te, Me);//tstar from equations 

		gas.Composition(1, Tstar, P2);

		double kf_star = gas.mix.kf;
		double mu_star = gas.mix.mu;
		double rho_star = gas.mix.rho;

		double cp_star = gas.mix.Cp * 1000; // needs unit converstion to joules
		double Re_star_x = rho_star * U2 * s / mu_star;
		double Pr_star = mu_star * cp_star / kf_star;

		double mf = 0;
		double r = 0;
		double C_h = 0;
		if (Re_star_x > ReCrit) {
			mf = sqrt(2);
			r = pow(Pr2, 1.0 / 3.0);
			C_h = 0.0296 / pow(Re_star_x, 0.2) * pow(Pr_star, -2.0 / 3.0) * mf;
		}
		else {
			mf = sqrt(3);
			r = sqrt(Pr2);
			C_h = 0.332 / sqrt(Re_star_x) * pow(Pr_star, -2.0 / 3.0) * mf;
		}


		double Hr = h2 + r * pow(U2, 2) / 2.0;
		qrefx = rho2 * U2 * C_h * (Hr - hw);
	}
	
	else{
		qrefx = 0; //Cutting off at mach 5 for first attempt, will attempt to justify.
		// if we cant justify it, then I will have to add CPG shock logic here.
	}

		return qrefx;
}


HeatingData GetHeating(const Trajectory& trajectory, double Rn, double deltaC, double x,VehicleType vehicleType){
	HeatingData result;
	double s = 1.039; //mm m for cone from data
	if (vehicleType == VehicleType::Conoid) {
		s = 1.01; // m from data
	}

		
	for (int i = 0;i < trajectory.t.size();i++) {

		//Find the values for V and alt_km
		double V = trajectory.V[i];//m/s
		double alt_km = trajectory.h[i] / 1000.0; // km, ALTITUDE

		//get fs props again
		AtmosProperties atm = getAtmosphere(alt_km);


		double T_inf = atm.T;//k
		double P_inf = atm.P;//pa

		//get stagnation point
		double qstag_i = getStagHeating(trajectory, Rn, atm, i);

		//get temp from ref method
		double qref_i = getRefHeating(trajectory, deltaC, s, atm, i);

		//update my lists
		result.t.push_back(trajectory.t[i]);
		double qs_cm = qstag_i * Wm2_to_Wcm2;
		double qr_cm = qref_i * Wm2_to_Wcm2;
		result.qstag.push_back(qs_cm);
		result.qref.push_back(qr_cm);

		//update peaks 
		if (qs_cm > result.qmax_stag) {
			result.qmax_stag = qs_cm;
		}
		if (qr_cm > result.qmax_ref) {
			result.qmax_ref = qr_cm;
		}
		if (i > 0) {

		//integrate the loads 
		double dt = result.t[i] - result.t[i - 1];
		result.qload_stag += dt * (result.qstag[i]);
		result.qload_ref += dt * (result.qref[i]);
		}
	}
		

	return result;
}