#include "EquilFlow.h"//your code must include this file
#include <vector>
#include <iostream>
#include <fstream>
using namespace std;

//This is a simpler driver program to test that the library is working properly

/* This Version uses the dot operator "." 
to access specific species and mixture properties. Mixture properties are 
stores in the data structure "mix". Properties for individual species are 
stored in the data structure "Spc". Spc is a vector where each element in 
the vector is for a single species and are in the order shown below in 
the gas model section.

This version also includes multiple gas model options listed below

"E5" = Earth 5 species [N2, O2, N, O, NO] 
"E6" = Earth 6 species [N2, O2, N, O, NO, Ar] 
"E7" = Earth 7 Species [N2, O2, N, O, NO, NO+, e-]
"E9" = Earth 9 Species [N2, O2, N, O, NO, NO+, N+, O+, e-]
"E10" = Earth 10 Species [N2, O2, N, O, NO, NO+, N+, O+, Ar, e-]
"E11" = Earth 11 Species [N2, O2, N, O, NO, N2+, O2+, NO+, N+, O+, e-] (not active yet)
"M6" = Mars 6 Species [CO2, CO, O2, O, N2, N]
"M9" = Mars 9 Species [CO2, CO, O2, O, N2, N, NO, NO+, e-]


*/
int main(int argc, char** argv)
{
	//vectors to store output, the vector output remains the same as before
	vector<double> X1,X2,X3,X4;

	//declare an EquilFlow object using the Earth 5 species gas model
	EquilFlow air5("E5"); //you can replace "air5" with whatever you want

	//declare another object using the Earth 9 species gas model
	EquilFlow air9("E9");

	ifstream altIn;
	air5.FreestreamTable(altIn);
	
	//Composition(opt, In1, In2)
	//solves for composition and thermodynamic properties given T and P: opt = 1, In1 = T in Kelvin, In2 = P in N/m^2
	//output X1 is an array with the composition mole fractions and thermodynamic properties
	X1 = air5.Composition(1, 6000.0, 20265.0);
	
	cout << "Option 1" << endl;

	for (int i = 0; i < X1.size(); ++i)
		cout << X1[i] << endl;
	cout << endl;

	//I want to know the mixture h and Cp, these are stored in the "mix" data structure
	cout << "Mixture Enthalpy: " << air5.mix.h << endl;
	cout << "Mixture Specific Heat: " << air5.mix.Cp<<endl<<endl;

//solves for composition and thermodynamic properties given P and h: opt = 2, In1 = P in N/m^2, In2 = h in kJ/kg
//output X2 is an array with the composition mole fractions and thermodynamic properties
	X2 = air5.Composition(2, 10132.5, 15000);
	cout << "Option 2" << endl;
	for (int i = 0; i < X2.size(); ++i)
		cout << X2[i] << endl;
	cout << endl;
	
	//I want to know some information about the species NO, in the Earth 5 model 
	//NO would be Spc[4]

	cout << air5.Spc[4].name << " Mole Fraction: " << air5.Spc[4].X << endl << endl;

//Do again for Earth 9
	X1.clear();
	X1 = air9.Composition(1, 6000.0, 20265.0);
	cout << "Option 1" << endl;
	for (int i = 0; i < X1.size(); ++i)
		cout << X1[i] << endl;
	cout << endl;

	//I want to know the mixture h and Cp, these are stored in the "mix" data structure
	cout << "Mixture Enthalpy: " << air9.mix.h << endl;
	cout << "Mixture Specific Heat: " << air9.mix.Cp<<endl<<endl;
	
	X2.clear();
	X2 = air9.Composition(2, 10132.5, 15000);
	cout << "Option 2" << endl;
	for (int i = 0; i < X2.size(); ++i)
		cout << X2[i] << endl;
	cout << endl;

	//I want to know some information about the species O, in the Earth 9 model 
	//O would be Spc[3], remember C++ is 0 based for array's and vectors

	cout << air9.Spc[3].name << " Mole Fraction: " << air9.Spc[3].X << endl << endl;

// Solves for the conditions downstream of a normal shock given altitude (km), Mach #
//Output X3 is the same as X2 but now includes downstream pressure P2(N/m^2) and velocity (m/s) in that order
    X3 = air9.NormalShock(60.0, 22.0);//disabled for AE 6355
	// user supplied P1,T1,U1 (N/m2),(K),(m/s)
 	X3 = air9.NormalShock(29.955, 247, 6931.57);
	cout << "Normal Shock" << endl;
	for (int i = 0; i < X3.size(); ++i)
		cout << X3[i] << endl;
	cout << endl;

	//I want the Temperature downstream and the velocity upstream and downstream
	cout << "Downstream Temperature: " << air9.mix.T << endl;
	cout << "Freestream Velocity: " << air9.Uinf << endl;
	cout << "Downstream Velocity: " << air9.mix.U2 << endl << endl; 

// Solves for the conditions downstream of a normal shock given altitude (km), Mach #, deflection angle in deg, wave angle override if necessary
//Output X4 is the same as X3 but now includes the wave angle in degrees 

	X4 = air9.ObliqueShock(45.0, 10.5, 20);// we expect an attached shock for this case
	
	// user supplied P1,T1,U1,deltac,BetaOverride = 0 for attached shock (N/m2),(K),(m/s),(deg)
	X4 = air9.ObliqueShock(287.13, 250.35, 3330.5, 20, 0);
	cout << "Oblique Shock - attached" << endl;
	for (int i = 0; i < X4.size(); ++i)
		cout << X4[i] << endl;
	cout << endl;
	//I want the wave angle
	cout << "Wave angle: " << air9.mix.Beta << endl << endl;
	X4.clear();

	//X4 = air9.ObliqueShock(45.0, 10.5, 60, 75);// we expect a detached shock for this case, so tell it the expected wave angle ie 75�
	// user supplied P1,T1,U1,deltac,BetaOverride = 75 for guess at wave angle for detached 
	// (N/m2),(K),(m/s),(deg)
	X4 = air9.ObliqueShock(287.13, 250.35, 3330.5, 60, 75);
	cout << "Oblique Shock - detached" << endl;
	for (int i = 0; i < X4.size(); ++i)
		cout << X4[i] << endl;

	cout << endl;
	





	return(0);
}