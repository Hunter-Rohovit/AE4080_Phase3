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
const double h0 = 120000.0;
const double dt = 0.5;

struct EntryConditions {
    double gamma;
    double V0;
};

const std::vector<EntryConditions> TABLE1 = {//all initial condition flight angles and velocities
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

void ExportTrajectory(const Trajectory& trajectory, const std::string& filename) {
    std::ofstream file(filename);//make file
    file << "Time,Altitude,Velocity\n";//header
    //populate rows
    for (int i = 0; i < trajectory.t.size(); i++) {
        file << trajectory.t[i]<< "," <<trajectory.h[i] << "," << trajectory.V[i]  << "\n";
    }
}
void ExportHeating(const HeatingData& heatingData, const std::string& filename) {
    std::ofstream file(filename);//make file
    file << "Time,q_stag_Wcm2,q_ref_Wcm2\n";//header
    //populate rows
    for (int i = 0; i < heatingData.t.size(); i++) {
        file << heatingData.t[i] << "," << heatingData.qstag[i] << "," << heatingData.qref[i] << "\n";
    }
}

//Export data in PESST format
void ExportPESST(const Trajectory& trajectory,const HeatingData& heatingData,const std::string& filename,bool stagnation) {

    const auto& heatFlux = stagnation ? heatingData.qstag : heatingData.qref;
    int length = trajectory.t.size();
    std::ofstream file(filename);//open the file

    file << "Time(s)     rho(kg/m3)    Pe (N/m2)    " << "V (m/s)     qdot(W/m2)        J (J/m2)\n";

    double heatLoad = 0.0;
    double q_old = 0.0;

    for (int i = 0; i < length; i++) {
        double alt = trajectory.h[i]* 1.0/ 1000.0;
        double t = trajectory.t[i];
        double V = trajectory.V[i];
       
        
        AtmosProperties atmfs = getAtmosphere(alt);//getting freestrem props
        double rho = atmfs.rho;
        double Pfs = atmfs.P;

        //Convert heat flux from W/cm^2 to W/m^2
        double q = heatFlux[i] * 1e4;

        //Integrate cumulative heat load (J/m^2)
        if (i > 0) {
            double timestep = t - trajectory.t[i - 1];
            heatLoad += 0.5 * (q + q_old) * timestep;}//integration by trapezoid

        //Write PESST formatted data
        file << std::fixed << std::setprecision(4)<< std::setw(12) << t << "  "
             << std::scientific << std::setprecision(6)<< std::setw(14) << rho << "  "
             << std::setw(14) <<Pfs << "  "<< std::fixed << std::setprecision(2) << std::setw(12) << V << "  "
             << std::scientific << std::setprecision(6)<< std::setw(14) << q << "  "<< std::setw(14) << heatLoad<< "\n";
        q_old = q;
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

        std::getline(row, cell, ',');
        double height = std::stod(cell);
        trajectory.h.push_back(height);  

        std::getline(row, cell, ',');
        double Vel = std::stod(cell);
        trajectory.V.push_back(Vel);

    }
    return trajectory;
}



void SweepTrajs(std::vector<double> alphas_deg_vec, double mass, double Aref, VehicleType type, const std::string& outputFolder) {
    
    
    std::filesystem::create_directories(outputFolder);//open directory
    
    //find the kind of vehicle and use it to write some file names 
    std::string name = "";
    if (type == VehicleType::Cone) {
        name = "Cone";
    }
    else {
    name = "Conoid";
    }

    

    int caseNumber = 0;//counter

    for (double alpha_deg : alphas_deg_vec) {
        for (const EntryConditions& condition : TABLE1) {
            caseNumber++;
            std::cout << "Case number: " << caseNumber << std::endl;
            //process the filename, 2 steps so i can use a format that allows me to trim some info


            std::ostringstream filename;
            filename << name << "_gamma" << (int)condition.gamma << "deg"
                << "_V" << std::fixed << std::setprecision(4) << condition.V0 << "kms"
                << "_alpha" << std::setprecision(1) << alpha_deg << "deg";
            std::string name = filename.str();
            std::string trajFile = outputFolder + "/" + name + "_trajectory.csv";

            //trajectory calculator
            State X0 = { condition.V0 * 1000.0, condition.gamma * PI / 180.0, h0 };
            Trajectory trajectory = CalculateTrajectory(X0, dt, mass, Aref, alpha_deg * PI / 180.0, type);


            //if the trajectory doesn't reach the ground (I added limits for time and if h>150km (that height means it will skip a long time) 
            //then it abort. the idea is we want the capsule to return to earth in a timely manner and not bounce around LEO for a long time
            //becuase presumably we care about accuracy in recovery 
            if (trajectory.h.back() > 0.0) {
                std::cout << name << " did not complete landing in reasoanble time" << std::endl;
                continue;
            }

            //count skips to make sure the type is compliant
            int skips = 0;
            for (int i = 1;i < trajectory.Y.size();i++) {
                if (trajectory.Y[i] >= 0 && trajectory.Y[i - 1] < 0.0) {
                    skips++;
                }
            }


            if (type == VehicleType::Cone) {//if it is a cone and skips, throw it out
                if (skips > 0) {
                    std::cout << name << " cone skipped - does not meet requirement" << std::endl;
                    continue;
                }
            }
            else if (skips == 0) {// if it is a conoid, and doesnt skip, throw it out

                std::cout << name << " conoid did not skip - does not meet requirement" << std::endl;
                continue;
            }

            //if the result reachees the ground and is valid, export
            ExportTrajectory(trajectory, trajFile);

        }
    }
}

void SweepHeating(const std::string& outputFolder, const std::string& folder) {
    std::filesystem::create_directories(outputFolder);
    std::ofstream summary(outputFolder + "/heating_summary.csv");
    summary << "Case,Vehicle,Gamma_deg,V0_kms,Alpha_deg,qmax_stag_Wcm2,qload_stag_Jcm2,qmax_ref_Wcm2,qload_ref_Jcm2\n";


    for (const auto& traj : std::filesystem::directory_iterator(folder)) {
        // Only process the two selected trajectory CSV files.
        if (!traj.is_regular_file() || traj.path().extension() != ".csv")
            continue;

        std::string path = traj.path().string();
        std::string name = traj.path().stem().string();

        if (name != "cone_gamma-10deg_V7.3452kms_alpha5.0deg_trajectory" &&
            name != "conoid_gamma-10deg_V7.3452kms_alpha24.0deg_trajectory")
            continue;

        //i dont actually save gamma, alpha, v0, etc so we have to get them from the file name
        //this did mean renaming the baseline files to match this format
        char vehicleName[10] = {};//ten chars is enough to get the name out 
        int gamma_deg = 0;
        double alpha_deg = 0.0;
        double V0 = 0.0;

        if (sscanf_s(name.c_str(), "%9[^_]_gamma%ddeg_V%lfkms_alpha%lfdeg",
                     vehicleName, (unsigned)sizeof(vehicleName), &gamma_deg, &V0, &alpha_deg) != 4)
            continue;
        //wanted to use sscanf, was forced to use the _s version by visual studio. I think the _s is safer somehow


        const Trajectory trajectory = LoadTrajectory(path);//pulls data from CSV and turns it into a trajectory
        if (trajectory.t.empty()) {
            std::cerr << "Empty or unreadable trajectory: " << path << std::endl;
            continue;
        }
        double tflight = trajectory.t.back() - trajectory.t.front();
        
        double x = 0.875;
        double Rn;
        double deltaC;
        std::string vehicle_tostring = vehicleName;

        //Only run the selected entry conditions
        if (gamma_deg != -10 || std::abs(V0 - 7.3452) > 1e-6)
            continue;

        //Get vehicle type and geometry
        VehicleType type;

        if (vehicle_tostring == "cone") {

            if (alpha_deg != 5.0)
                continue;

            type = VehicleType::Cone;
            Rn = 0.1;
            deltaC = 40.6 * PI / 180.0;
        }
        else if (vehicle_tostring == "conoid") {

            if (alpha_deg != 24.0)
                continue;

            type = VehicleType::Conoid;
            Rn = 1.5;
            deltaC = 30.0 * PI / 180.0;
        }
        else {
            continue;
        }
        std::cout << name<< ": " << tflight << std::endl;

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