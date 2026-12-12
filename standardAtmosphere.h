#ifndef STANDARD_ATMOSPHERE_H
#define STANDARD_ATMOSPHERE_H

struct AtmosProperties {
    double P;
    double T;
    double rho;
    double a;
};

AtmosProperties stdAtmosModel1972(double altitude);
AtmosProperties stdAtmosModel1962(double altitude);
AtmosProperties getAtmosphere(double Altitude);

#endif