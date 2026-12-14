#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <string>
#include <sstream>
#include <vector>
#include <filesystem>
#include "trajectory.h"
#include "Aerodynamics.h"
#include "Heating.h"
#include <cstdio>
#include <stdexcept>
#include "standardAtmosphere.h"

const double PI = 3.14159265;
const double MAXSKIPS = 4; // personal requirement, delete vehicles with a ton of skips 
struct EntryConditions {
    double gamma;
    double V0;
};

const std::vector<EntryConditions> TABLE1 = {
    { -1.0, 7.9999 },
    { -2.0, 7.9772 },
    { -3.0, 7.9398 },
    { -4.0, 7.8885 },
    { -5.0, 7.8239 },
    { -6.0, 7.7473 },
    { -7.0, 7.6599 },
    { -8.0, 7.5628 },
    { -9.0, 7.4575 },
    { -10.0, 7.3452 }
};

struct Vehicle {
    std::string name;
    VehicleType type;
    double mass;
    double Aref;
    std::vector<double> alphas_deg;
};


void ExportTrajectory(const Trajectory& trajectory, const std::string& filename) {

    std::ofstream file(filename);

    file << "Time,Altitude,Velocity\n";
    for (size_t i = 0; i < trajectory.t.size(); i++) {
        file << trajectory.t[i]<< "," <<trajectory.h[i] << "," << trajectory.V[i]  << "\n";
    }

    file.close();

    std::cout << "Case" << filename << " exported to folder." << std::endl;
}
void ExportHeating(const HeatingData& heatingData, const std::string& filename) {
    std::ofstream file(filename);
    file << "Time,q_stag_Wcm2,q_ref_Wcm2\n";


    for (int i = 0; i < heatingData.t.size(); i++) {
        file << heatingData.t[i] << "," << heatingData.qstag[i] << "," << heatingData.qref[i] << "\n";
    }
    file.close();

    std::cout << "Case" << filename << " exported to folder" << std::endl;
}

//Export trajectory and heating data in PESST short format
void ExportPESST(const Trajectory& trajectory,const HeatingData& heatingData,const std::string& filename,bool stagnation) {

    const auto& heatFlux = stagnation ? heatingData.qstag : heatingData.qref;
    size_t n = trajectory.t.size();

    std::ofstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open " + filename);
    }

    file << "Time(s)     rho(kg/m3)    Pe (N/m2)    " << "V (m/s)     qdot(W/m2)        J (J/m2)\n";

    double J = 0.0;
    double q_prev = 0.0;

    for (size_t i = 0; i < n; i++) {

        double t = trajectory.t[i];
        double V = trajectory.V[i];
        double alt_km = trajectory.h[i] / 1000.0;

        //Get freestream atmospheric properties
        AtmosProperties atm = getAtmosphere(alt_km);

        double rho = atm.rho;
        double P = atm.P;

        //Convert heat flux from W/cm^2 to W/m^2
        double q = heatFlux[i] * 1e4;

        //Integrate cumulative heat load (J/m^2)
        if (i > 0) {
            double dt = t - trajectory.t[i - 1];
            J += 0.5 * (q + q_prev) * dt;}

        //Write PESST formatted data
        file << std::fixed << std::setprecision(4)<< std::setw(12) << t << "  "
             << std::scientific << std::setprecision(6)<< std::setw(14) << rho << "  "
             << std::setw(14) << P << "  "<< std::fixed << std::setprecision(2) << std::setw(12) << V << "  "
             << std::scientific << std::setprecision(6)<< std::setw(14) << q << "  "<< std::setw(14) << J << "\n";
        q_prev = q;
    }

    file.close();

    std::cout << filename << " exported." << std::endl;
}

Trajectory LoadTrajectory(const std::string& filename) {
    //this function can read a trajectory. will be needed to reduce the number of runs we do
    Trajectory trajectory;
    std::ifstream file(filename);//open file

    std::string line;//configure string which holds the info from the line
    std::getline(file, line);//delete header 

    while (std::getline(file, line)) {
        if (line.empty()) continue;

        //pulls the row
        std::stringstream row(line);
        //configure cell item
        std::string cell;

        //get each thing and then add it to trajectory
        std::getline(row, cell, ',');
        double time = std::stod(cell);
        trajectory.t.push_back(time);

        //baseline info does not record or need this
        //std::getline(row, cell, ',');
        //double Yval = std::stod(cell);
        //trajectory.Y.push_back(Yval * PI / 180.0);//need to go to rads 

        std::getline(row, cell, ',');
        double height = std::stod(cell);
        trajectory.h.push_back(height);  

        std::getline(row, cell, ',');
        double Vel = std::stod(cell);
        trajectory.V.push_back(Vel);


    }

    return trajectory;
}
int skipCounter(const Trajectory& trajectory) {

    //check how many times a trajectory skips, used to discard trajectories that  dont skip enough on conids
    int skips = 0;
    for (int i = 1;i < trajectory.Y.size();i++) {
        if (trajectory.Y[i] >= 0 && trajectory.Y[i - 1] < 0.0) {
            skips++;
        }
    }
    return skips;
}

void SweepTrajs(const std::vector<Vehicle>& vehicles, const std::string& outputFolder) {

    const double h0 = 120000.0;  
    const double dt = 0.5;

    std::filesystem::create_directories(outputFolder);
   
    int caseNumber = 0;
    for (const Vehicle& vehicle : vehicles) {
        for (double alpha_deg : vehicle.alphas_deg) {

            for (const EntryConditions& condition : TABLE1) {
                caseNumber++;
                 std::cout <<"Case number (of 90): "<< caseNumber << std::endl;
                //process the filename, 2 steps so i can use a format that allows me to trim some info
                //Generate filename using stringstream
                std::ostringstream filename;

                filename << vehicle.name << "_gamma" << (int)condition.gamma << "deg"
                        << "_V" << std::fixed << std::setprecision(4) << condition.V0 << "kms"
                        << "_alpha" << std::setprecision(1) << alpha_deg << "deg";

                std::string name = filename.str();
                std::string trajFile = outputFolder + "/" + name + "_trajectory.csv";

                //trajectory calculator
                State X0 = { condition.V0 * 1000.0, condition.gamma * PI / 180.0, h0 };
                Trajectory trajectory = CalculateTrajectory(X0, dt, vehicle.mass, vehicle.Aref, alpha_deg * PI / 180.0, vehicle.type);


                //if the trajectory doesn't reach the ground (I added limits for time and if h>150km (that height means it will skip a long time) 
                //then it abort. the idea is we want the capsule to return to earth in a timely manner and not bounce around LEO for a long time
                //becuase presumably we care about accuracy in recovery 
                if (trajectory.h.back() > 0.0) {
                    std::cout << name << " did not complete landing in reasoanble time" << std::endl;
                    continue;
                }

                int skips = skipCounter(trajectory);
                if (vehicle.type == VehicleType::Cone) {
                    if (skips > 0) {
                        std::cout << name << " cone skipped - does not meet requirement" << std::endl;
                        continue;
                    }
                }
                else if (skips == 0) {
                    
                    std::cout << name << " conoid did not skip - does not meet requirement" << std::endl;
                    continue;
                }
                else if (skips > MAXSKIPS){
                    std::cout << name << " coniod skipped more than four times, discarding" << std::endl;
                    continue;
                }   
                //if the result reachees the ground and is valid, export
                ExportTrajectory(trajectory, trajFile);

            }
        }
    }
}
void SweepHeating(const std::string& outputFolder, const std::string& folder) {
    std::filesystem::create_directories(outputFolder);
    std::string summaryPath = outputFolder + "/heating_summary.csv";

    bool writeHeader = !std::filesystem::exists(summaryPath) || std::filesystem::file_size(summaryPath) == 0;

    std::ofstream summary(summaryPath, std::ios::app);

    if (writeHeader) {
        summary << "Case,Vehicle,Gamma_deg,V0_kms,Alpha_deg,qmax_stag_Wcm2,qload_stag_Jcm2,qmax_ref_Wcm2,qload_ref_Jcm2\n";
    }


    for (const auto& traj : std::filesystem::directory_iterator(folder)) {
        std::string path = traj.path().string();
        std::string name = traj.path().stem().string();

        //i dont actually save gamma, alpha, v0, etc so we have to get them from the file name
        //this did mean renaming the baseline files to match this format
        char vehicleName[10];
        int gamma_deg;
        double alpha_deg;
        double V0;
        sscanf_s(name.c_str(), "%31[^_]_gamma%ddeg_V%lfkms_alpha%lfdeg",vehicleName, (unsigned)sizeof(vehicleName),&gamma_deg, &V0, &alpha_deg);
        //wanted to use sscanf, was forced to use the _s version by visual studio


        const Trajectory trajectory = LoadTrajectory(path);//pulls data from CSV and turns it into a trajectory
        double tflight = trajectory.t.size() / 2.0;
        
        double x = 0.875;
        double Rn;
        double deltaC;
        std::string vehicle_tostring = vehicleName;

        //Get vehicle type and geometry
        VehicleType type;

        if (vehicle_tostring == "cone") {

            type = VehicleType::Cone;
            Rn = 0.1;
            deltaC = 40.6 * PI / 180.0;
        }
        else if (vehicle_tostring == "conoid") {


            type = VehicleType::Conoid;
            Rn = 1.5;
            deltaC = 30.0 * PI / 180.0;
        }
        else {
            continue;
        }
        std::cout << name<< ": " << tflight << std::endl;

       //Skip non-converging cases
        if ((vehicle_tostring == "cone" &&
            ((gamma_deg == -3 && alpha_deg == 2.0) ||
            (gamma_deg == -4 && alpha_deg == 0.0) ||
            (gamma_deg == -5 && alpha_deg == 3.0)))

            ) {

            std::cout << "Skipping non-converging case: "
                    << name << std::endl;
            continue;
        }
        //don't re-run cases
        if (std::filesystem::exists(
            outputFolder + "/" + name + "_PESST_stag.txt") &&
            std::filesystem::exists(
                outputFolder + "/" + name + "_PESST_ref.txt") &&
            std::filesystem::exists(
                outputFolder + "/" + name + "_heating.csv")) {
            continue;
        }

        

        //continue;
        //run heating code. this will take a while sadly.
        HeatingData HeatData = GetHeating(trajectory, Rn, deltaC, x, type);

        //Export heating data for each trajectory
        std::string heatFile = outputFolder + "/" + name + "_heating.csv";
        ExportHeating(HeatData, heatFile);

        //Export stagnation heating for PESST
        ExportPESST(trajectory, HeatData, outputFolder + "/" + name + "_PESST_stag.txt", true);

        //Export reference temperature heating for PESST
        ExportPESST(trajectory,HeatData,outputFolder + "/" + name + "_PESST_ref.txt",false);
        
        //pull peak values and loads
        double qmax_stag = HeatData.qmax_stag;
        double qload_stag = HeatData.qload_stag;
        double qmax_ref = HeatData.qmax_ref;
        double qload_ref = HeatData.qload_ref;

        //pull data
        std::vector<double> qstag = HeatData.qstag;
        std::vector<double> qref = HeatData.qref;

        //try to get the data into a file for processing
        summary << name << "," << vehicle_tostring << "," << gamma_deg << "," << V0 << "," << alpha_deg << ","<< HeatData.qmax_stag << "," << HeatData.qload_stag << ","<< HeatData.qmax_ref << "," << HeatData.qload_ref << "\n";
        summary.flush();
        //printing statments:
        std::cout<<"\n" << vehicle_tostring << " --- gamma = " << gamma_deg << " --- alpha = " << alpha_deg << "\n qmax STAG : " << HeatData.qmax_stag << "       Qload STAG : " << HeatData.qload_stag << "\nQmax REF : "
        << HeatData.qmax_ref << "    Qload REF:  " << HeatData.qload_ref << std::endl;
    }
}



int main() {

    std::cout << "Program started" << std::endl;

    //cone geometry
    double a = 1.5;// m
    double b = 1.0;// m

    // conid geometry
    double SF = 1.2; //scale factor
    double deltaC = 30.0 * PI / 180.0;    // rad, deflection angle
    std::vector<Vehicle> vehicles = {
        { "cone",   VehicleType::Cone,   500.0, PI * a * b,
          { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0 } },
        { "conoid", VehicleType::Conoid, 500.0, (4.0 / 3.0) * SF * SF * pow((1.123812 / cos(deltaC)), 3),
          { 12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0 } }
    };

    //SweepTrajs(vehicles, "sweep_trajectories");
    SweepHeating("HeatingDataFolder_v2", "sweep_trajectories_v2");

}