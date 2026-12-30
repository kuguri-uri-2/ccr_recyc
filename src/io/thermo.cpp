#include "model/thermo.hpp"
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace ccr {
IdealGasThermo parse_ideal_thermo(std::istream& in,const Network& net) {
    std::string line;std::map<std::string,std::vector<EnthalpyPoint>> data;bool header=false;
    while(std::getline(in,line)) {
        if(!line.empty()&&line.back()=='\r') line.pop_back();
        if(!header) {if(line!="# CCR_IDEAL_ENTHALPY_V1") throw std::runtime_error("Missing explicit ideal enthalpy format/version header.");header=true;continue;}
        const auto comment=line.find('#');if(comment!=std::string::npos) line.erase(comment);
        std::istringstream row(line);row>>std::ws;if(row.eof()) continue;
        std::string name,trailing;EnthalpyPoint point;
        if(!(row>>name>>point.temperature_K>>point.enthalpy_J_kmol>>point.cp_J_kmol_K)||(row>>trailing)) throw std::runtime_error("Malformed ideal enthalpy row.");
        data[name].push_back(point);
    }
    if(!in.eof()||!header) throw std::runtime_error("Failed to read ideal enthalpy data.");
    std::vector<SpeciesEnthalpy> species;for(auto& item:data) species.push_back({item.first,std::move(item.second)});
    return IdealGasThermo(net,std::move(species));
}
IdealGasThermo load_ideal_thermo(const std::filesystem::path& path,const Network& net) {
    std::ifstream in(path);if(!in) throw std::runtime_error("Cannot open ideal component enthalpy table.");return parse_ideal_thermo(in,net);
}
}
