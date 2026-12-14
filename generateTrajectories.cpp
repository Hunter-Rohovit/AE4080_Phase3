// Standalone trajectory generator. Compile separately from main.cpp.
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <string>
#include <sstream>
#include <vector>
#include <filesystem>
#include <stdexcept>
#include "trajectory.h"
#include "Aerodynamics.h"

const double PI = 3.14159265;
const int MAXSKIPS = 4; // Maximum number of skips allowed 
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

    if (!file.is_open()) {
        throw std::runtime_error("Could not open " + filename);
    }

    file << "Time,Altitude,Velocity\n";
    for (size_t i = 0; i < trajectory.t.size(); i++) {
        file << trajectory.t[i]<< "," <<trajectory.h[i] << "," << trajectory.V[i]  << "\n";
    }

    file.close();

    std::cout << "Case " << filename << " exported to folder." << std::endl;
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
   
    size_t totalCases = 0;
    for (const Vehicle& vehicle : vehicles) {
        totalCases += vehicle.alphas_deg.size() * TABLE1.size();
    }

    size_t caseNumber = 0;
    size_t exported = 0;
    for (const Vehicle& vehicle : vehicles) {
        for (double alpha_deg : vehicle.alphas_deg) {

            for (const EntryConditions& condition : TABLE1) {
                caseNumber++;
                std::cout << "Case " << caseNumber << " of " << totalCases << std::endl;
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
                if (trajectory.h.empty() || trajectory.h.back() > 0.0) {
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
                ++exported;

            }
        }
    }
    std::cout << "Exported " << exported << " of " << totalCases
              << " trajectories to " << outputFolder << std::endl;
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

    // Generate trajectories only; no heating calculations.
    SweepTrajs(vehicles, "sweep_trajectories_v2");
    return 0;

}