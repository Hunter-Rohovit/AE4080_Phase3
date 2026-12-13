#include <cmath>
#include "standardAtmosphere.h"

//Air Properties at sea level
const double MW0 = 28.97; // molecular weight at sea level
const double R_u = 8314; // J/kmol*K, universal gas constant 
const double gamma = 1.4; //ratio of speific heats
const double R_air = R_u/MW0; // J/kg*K

//Constants
const double g0 = 9.81; // m/s^2, gravititational acceleration at sea level
const double R0 = 6356.766; //km, earth's radius

//1972 Standard Atmosphere Model Table
struct AtmosLayer1972 {
    double h_low; // geopotential altitude lower bound, km
    double h_high; // geopotential altitude upper bound, km
    double z_top; // geometric altitude top of layer, km
    double Lh; // lapse rate, K/km
    double Tm; // molecular scale temperature, K
    double P; // pressure at base of layer, Pa
};
//Reference values and constants for 0-86km
AtmosLayer1972 lowerAtmosLayers[] = {
    {0.0,   11.0,   11.0102, -6.5, 288.15, 101325.0},
    {11.0,  20.0,   20.0631,  0.0, 216.65, 22631.95},
    {20.0,  32.0,   32.1619,  1.0, 216.65, 5474.79},
    {32.0,  47.0,   47.3501,  2.8, 228.65, 868.01},
    {47.0,  51.0,   51.4125,  0.0, 270.65, 110.9},
    {51.0,  71.0,   71.8020, -2.8, 270.65, 66.94},
    {71.0,  84.852, 86.0,    -2.0, 214.65, 3.956}
};

//1962 Standard Atmosphere Model Table
struct AtmosLayer1962 {
    double z_low; // geometric altitude range lower bound, km
    double z_high; // geometric altitude range upper bound, km
    double L;  // Temperature lapse rate, K/km
    double Tm; // molecular scale temperature, K
    double T; // kinetic temperature, K
    double MW;  // molecular weight, kg/kmol
    double P;  // pressure at lower bound, Pa
};
//Reference values and constants for 86-150km
AtmosLayer1962 upperAtmosLayers[] = {
    {86.0,  100.0,  1.6481, 186.945, 186.946, 28.9644, 0.344180},
    {100.0, 110.0,  5.0,    210.65,  210.02,  28.88,   0.029073},
    {110.0, 120.0, 10.0,    260.65,  257.0,   28.56,   0.006801},
    {120.0, 150.0, 20.0,    360.65,  349.49,  28.08,   0.002247}
};

//Function for 1972 atmospheric model. Function is called when altitude <86km
AtmosProperties stdAtmosModel1972(double altitude){

    //convert from geometric to geopotential altitude h
    double h = R0*altitude / (R0+altitude);
    int layer = 6;   // default to top layer 

    //use a for loop to determine which layer the geopotential altitude is in
    for(int i = 0; i<7; i++){
        if (h>=lowerAtmosLayers[i].h_low && h<lowerAtmosLayers[i].h_high){
            layer = i;
            break;
        }
    }

    //find reference values and constants for the found layer
    double Lh = lowerAtmosLayers[layer].Lh;
    double Tm_i = lowerAtmosLayers[layer].Tm;
    double P_i = lowerAtmosLayers[layer].P;
    double h_i = lowerAtmosLayers[layer].h_low;

    //Calculate Temperature
    double Tm = Tm_i + Lh * (h - h_i);

    //Calculate Pressure
    double P;
    //non-isothermal case
    if(Lh != 0.0){
        P = P_i * pow(Tm_i / Tm, g0 * MW0 / (R_u * Lh / 1000));
    }
    //isothermal case
    else{
        P = P_i * exp(-g0 * MW0 * ((h - h_i) * 1000) / (R_u * Tm_i));
    }

    //Calculate Air Density
    double rho = P / (R_u / MW0 * Tm);
    
    //Calculate speed of sound
    double a = sqrt(gamma * R_u / MW0 *Tm);

    AtmosProperties properties;
    //return calculated air properties
    properties.P = P;
    properties.T = Tm;
    properties.rho = rho;
    properties.a = a;

    return properties;

}
//Function for 1962 atmospheric model. Function is called when geometric altitude > 86km
AtmosProperties stdAtmosModel1962(double altitude){
    //use a for loop to determine which layer the geometric altitude is in
    int layer = 3;//default to the top layer
    for(int i = 0; i<4; i++){
        if (altitude >= upperAtmosLayers[i].z_low && altitude < upperAtmosLayers[i].z_high){
            layer = i;
            break;
        }
    }

    //find reference values and constants for the found layer
    double z_i = upperAtmosLayers[layer].z_low;
    double z_high = upperAtmosLayers[layer].z_high;
    double Lz = upperAtmosLayers[layer].L; 
    double Tm_i = upperAtmosLayers[layer].Tm;
    double T_i = upperAtmosLayers[layer].T;
    double MW_i = upperAtmosLayers[layer].MW;
    double P_i = upperAtmosLayers[layer].P;

    //define constants
    double b = 3.31e-7; // 1/m
    double R = 287; //specific gas constant, J/kg*K

    //Calculate Molecular Scale Temperature
    double Tm = Tm_i +Lz*(altitude - z_i);

    //Calculate Kinetic Temperature

    //first interpolate for MW at altitude 
    //(if last layer, just use MW_i since MW at 150km is unknown)
    double MW_upperBound;
    if(layer != 3){ //
        MW_upperBound = upperAtmosLayers[layer+1].MW;
    }
    else{
        MW_upperBound = MW_i;
    }
    double MW = MW_i + (altitude - z_i) / (z_high - z_i) * (MW_upperBound -MW_i);
    double T = Tm*MW/MW0;

    //Convert to meters for eq. 12a
    double z = altitude *1000; // m
    double zi_m = z_i *1000; // m
    double Lz_m = Lz /1000; // K/m

    //Calculate Pressure
    double pow_p = -(g0 / (R * Lz_m) * (1+b*(Tm_i/Lz_m - zi_m)));
    double P = P_i*pow(Tm/Tm_i, pow_p) * exp(g0*b/(R*Lz_m)*(z - zi_m));

    //Calculate density
    double rho = P / (R * Tm);

    //Calculate speed of sound
    double a = sqrt(gamma * R * Tm);
    
    AtmosProperties properties;
    //return calculated air properties
    properties.P = P;
    properties.T = T;
    properties.rho = rho;
    properties.a = a;

    return properties;

}

AtmosProperties getAtmosphere(double Altitude){

    if(Altitude<=86){
        return stdAtmosModel1972(Altitude);
    }
    else{
        return stdAtmosModel1962(Altitude);
    }

}

