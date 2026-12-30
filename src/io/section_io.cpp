#include "simulation/section.hpp"
#include <cmath>
#include <fstream>
#include <map>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ccr {
namespace {
std::string trim(const std::string& s) {
    const auto first=s.find_first_not_of(" \r\n\t");if(first==std::string::npos)return {};
    return s.substr(first,s.find_last_not_of(" \r\n\t")-first+1);
}
double number(const std::string& s,const std::string& key) {
    std::size_t end=0;double value=0;
    try{value=std::stod(s,&end);}catch(const std::exception&){throw std::runtime_error("Invalid section number: "+key);}
    if(end!=s.size()||!std::isfinite(value))throw std::runtime_error("Expected finite section number: "+key);
    return value;
}
std::size_t integer(double value,const char* key) {
    if(value<1||value>1000000||std::floor(value)!=value)throw std::runtime_error(std::string("Invalid positive integer: ")+key);
    return static_cast<std::size_t>(value);
}
}
SectionFiles load_section_settings(const std::filesystem::path& path) {
    std::ifstream input(path);if(!input)throw std::runtime_error("Cannot read section settings: "+path.u8string());
    std::string line;
    std::getline(input,line);
    const bool utf8=line.compare(0,3,"\xef\xbb\xbf")==0;
    if(utf8)line.erase(0,3);
    if(trim(line)!="# CCR_SECTION_V1")throw std::runtime_error("Expected # CCR_SECTION_V1 header.");
    std::map<std::string,std::string> values;std::set<std::string> groups;std::string group;
    while(std::getline(input,line)) {
        line=trim(line.substr(0,line.find('#')));if(line.empty())continue;
        if(line[0]=='[') {
            if(line!="[recycle]"&&!std::regex_match(line,std::regex("\\[bed[1-3]\\]")))throw std::runtime_error("Unknown section settings group: "+line);
            group=line.substr(1,line.size()-2);
            if(!groups.insert(group).second)throw std::runtime_error("Duplicate section settings group.");
            continue;
        }
        const auto equal=line.find('=');
        if(equal==std::string::npos||line.find('=',equal+1)!=std::string::npos)throw std::runtime_error("Expected section key = value.");
        const auto key=(group.empty()?"":group+".")+trim(line.substr(0,equal));const auto value=trim(line.substr(equal+1));
        if(key.empty()||value.empty()||!values.emplace(key,value).second)throw std::runtime_error("Empty or duplicate section setting: "+key);
    }
    if(input.bad())throw std::runtime_error("Failed to read section settings.");
    const auto take=[&](const std::string& key)->std::string {
        const auto it=values.find(key);if(it==values.end())throw std::runtime_error("Missing section setting: "+key);
        auto value=it->second;values.erase(it);return value;
    };
    const auto required_number=[&](const std::string& key){return number(take(key),key);};
    const auto optional_number=[&](const std::string& key,double fallback){return values.count(key)?required_number(key):fallback;};
    const auto file=[&](const std::string& key) {
        const auto text=take(key);
        const auto value=utf8?std::filesystem::u8path(text):std::filesystem::path(text);
        return std::filesystem::absolute(value.is_absolute()?value:path.parent_path()/value).lexically_normal();
    };
    SectionFiles files;
    files.mechanism=file("mechanism_file");files.kinetics=file("kinetics_file");
    files.thermo=file("thermo_file");files.molecular_weights=file("molecular_weights_file");
    if(values.count("units_reference_file"))files.units_reference=file("units_reference_file");
    auto& settings=files.settings;
    const auto count=integer(required_number("beds"),"beds");if(count>3)throw std::runtime_error("At most three beds are supported by this parameter import.");
    const bool has_recycle=groups.count("recycle")!=0;
    const bool by_wait=values.count("recycle.wait_temperature_C")!=0;
    if(values.count("calibration_file")) {
        if(!has_recycle)throw std::runtime_error("calibration_file requires [recycle].");
        files.calibration=file("calibration_file");
        files.calibration_reference=file("calibration_reference_file");
    }
    settings.particle_density_kg_m3=required_number("particle_density_kg_m3");settings.void_fraction=required_number("void_fraction");
    if(values.count("particle_diameter_m")) {
        settings.particle_diameter_m=required_number("particle_diameter_m");
        if(!has_recycle||files.calibration.empty())
            throw std::runtime_error("Automatic bed pressure loss requires recycle and calibration_file.");
        if(*settings.particle_diameter_m<=0||settings.void_fraction<=0)
            throw std::runtime_error("Ergun pressure loss requires positive particle_diameter_m and void_fraction.");
    }
    settings.catalyst_circulation_kg_h=required_number("catalyst_circulation_kg_h");
    settings.regenerated_coke_wt_percent=required_number("regenerated_coke_wt_percent");
    settings.integration.relative_tolerance=optional_number("relative_tolerance",settings.integration.relative_tolerance);
    settings.integration.absolute_tolerance_kmol_s=optional_number("absolute_tolerance_kmol_s",settings.integration.absolute_tolerance_kmol_s);
    settings.integration.initial_step_m3=optional_number("initial_step_m3",settings.integration.initial_step_m3);
    settings.integration.minimum_step_m3=optional_number("minimum_step_m3",settings.integration.minimum_step_m3);
    settings.integration.max_attempts=integer(optional_number("max_attempts",static_cast<double>(settings.integration.max_attempts)),"max_attempts");
    settings.coc_absolute_tolerance_wt_percent=optional_number("coc_absolute_tolerance_wt_percent",settings.coc_absolute_tolerance_wt_percent);
    settings.coc_relative_tolerance=optional_number("coc_relative_tolerance",settings.coc_relative_tolerance);
    settings.coc_max_iterations=integer(optional_number("coc_max_iterations",static_cast<double>(settings.coc_max_iterations)),"coc_max_iterations");
    settings.signed_trace_fraction_limit=optional_number("signed_trace_fraction_limit",0);
    settings.outlet_trace_cleanup_fraction_limit=optional_number("outlet_trace_cleanup_fraction_limit",0);
    if(values.count("coke_consumption")) {
        const auto model=take("coke_consumption");
        if(model=="weighted")settings.coke_consumption=CokeConsumption::weighted;
        else if(model!="fixed")throw std::runtime_error("Expected coke_consumption fixed or weighted.");
    }
    if(values.count("pressure_model")) {
        const auto model=take("pressure_model");
        if(model=="load_dependent")settings.pressure_model=PressureModel::load_dependent;
        else if(model!="fixed")throw std::runtime_error("Expected pressure_model fixed or load_dependent.");
    }
    std::vector<double> temperature_biases;
    for(std::size_t i=0;i<count;++i) {
        const auto p="bed"+std::to_string(i+1)+".";SectionBedSettings bed;
        bed.catalyst_weight_kg=required_number(p+"catalyst_weight_kg");
        if(settings.particle_diameter_m) {
            if(values.count(p+"pressure_drop_kPa"))
                throw std::runtime_error("Automatic bed pressure loss conflicts with "+p+"pressure_drop_kPa.");
            bed.reaction_path_length_m=required_number(p+"reaction_path_length_m");
            if(bed.reaction_path_length_m<=0)
                throw std::runtime_error("Expected positive "+p+"reaction_path_length_m.");
        } else {
            bed.pressure_drop_Pa=1000*(has_recycle?optional_number(p+"pressure_drop_kPa",0):required_number(p+"pressure_drop_kPa"));
        }
        bed.upstream_pressure_drop_Pa=1000*optional_number(p+"upstream_pressure_drop_kPa",0);
        if(!files.calibration.empty()&&values.count(p+"upstream_inlet_gap_resistance_per_m4"))
            throw std::runtime_error("Interstage resistances come from calibration_file when supplied.");
        bed.upstream_inlet_gap_resistance_per_m4=optional_number(p+"upstream_inlet_gap_resistance_per_m4",0);
        if(bed.upstream_inlet_gap_resistance_per_m4<0||
           (settings.pressure_model==PressureModel::fixed&&bed.upstream_inlet_gap_resistance_per_m4!=0)||
           (settings.pressure_model==PressureModel::load_dependent&&bed.upstream_pressure_drop_Pa!=0))
            throw std::runtime_error("Conflicting pressure model settings.");
        if(i>0&&files.calibration.empty()&&settings.pressure_model==PressureModel::load_dependent&&bed.upstream_inlet_gap_resistance_per_m4<=0)
            throw std::runtime_error("Positive upstream inlet-gap resistance required in load-dependent mode.");
        if(by_wait) {
            if(values.count(p+"reheat_temperature_C"))throw std::runtime_error("Use temperature biases with wait_temperature_C.");
            temperature_biases.push_back(optional_number(p+"temperature_bias_C",0));
        }
        if(has_recycle) {
            const double expected_recycle=i==0?1:0;
            if(optional_number(p+"recycle_gas_fraction",expected_recycle)!=expected_recycle)
                throw std::runtime_error("This flowsheet sends all recycle to bed 1.");
            if(optional_number(p+"bypass_fraction",0)!=0)
                throw std::runtime_error("This flowsheet requires zero reactor bypass.");
        }
        if(values.count(p+"reheat_temperature_C"))bed.reheat_temperature_K=required_number(p+"reheat_temperature_C")+273.15;
        if(values.count(p+"heater_efficiency")) {
            if(!files.calibration.empty())throw std::runtime_error("Heater efficiency comes from calibration_file when supplied.");
            bed.heater_efficiency=required_number(p+"heater_efficiency");
            if(*bed.heater_efficiency<=0||*bed.heater_efficiency>1)
                throw std::runtime_error("Heater efficiency must be in (0, 1].");
        }
        if(bed.catalyst_weight_kg<=0||bed.pressure_drop_Pa<0||bed.upstream_pressure_drop_Pa<0||(bed.reheat_temperature_K&&*bed.reheat_temperature_K<=0))throw std::runtime_error("Invalid bed settings.");
        if(i==0&&(bed.upstream_pressure_drop_Pa!=0||bed.reheat_temperature_K||bed.upstream_inlet_gap_resistance_per_m4!=0))throw std::runtime_error("First-bed T/P must be supplied by the inlet file.");
        settings.beds.push_back(bed);
    }
    if(has_recycle) {
        files.separator_properties=file("recycle.separator_properties_file");
        if(values.count("recycle.initialization_file"))
            files.recycle_initialization=file("recycle.initialization_file");
        if(values.count("recycle.save_initialization_file"))
            files.recycle_initialization_output=file("recycle.save_initialization_file");
        auto& recycle=files.recycle.emplace();
        if(values.count("recycle.refsrk_components_file")||values.count("recycle.refsrk_interactions_directory")) {
            if(files.calibration.empty())throw std::runtime_error("REFSRK PSEP requires a calibration_file for isomerization.");
            files.refsrk_components=file("recycle.refsrk_components_file");
            files.refsrk_interactions_directory=file("recycle.refsrk_interactions_directory");
            recycle.psep_isomerization.emplace();
        }
        recycle.hydrogen_to_feed_ratio=required_number("recycle.hydrogen_to_feed_ratio");
        if(by_wait) {
            const double wait=required_number("recycle.wait_temperature_C")+273.15;
            double total_weight=0,weighted_bias=0;
            for(std::size_t i=0;i<count;++i) {
                total_weight+=settings.beds[i].catalyst_weight_kg;
                weighted_bias+=settings.beds[i].catalyst_weight_kg*temperature_biases[i];
            }
            const double base=wait-weighted_bias/total_weight;
            recycle.first_bed_temperature_K=base+temperature_biases.front();
            for(std::size_t i=1;i<count;++i)settings.beds[i].reheat_temperature_K=base+temperature_biases[i];
        } else {
            recycle.first_bed_temperature_K=required_number("recycle.first_bed_temperature_C")+273.15;
        }
        recycle.separator_temperature_K=required_number("recycle.separator_temperature_C")+273.15;
        recycle.separator_pressure_Pa=1000*required_number("recycle.separator_pressure_kPa");
        recycle.hot_end_approach_K=required_number("recycle.hot_end_approach_C");
        if(files.calibration.empty()) {
            recycle.effluent_resistance_per_m4=required_number("recycle.effluent_resistance_per_m4");
            recycle.suction_resistance_per_m4=required_number("recycle.suction_resistance_per_m4");
            recycle.discharge_resistance_per_m4=required_number("recycle.discharge_resistance_per_m4");
        }
        if(values.count("recycle.product_temperature_C")||values.count("recycle.product_pressure_kPa"))
            recycle.product=RecycleSettings::ProductState{
                required_number("recycle.product_temperature_C")+273.15,
                1000*required_number("recycle.product_pressure_kPa")};
        recycle.flow_absolute_tolerance_kmol_h=optional_number("recycle.flow_absolute_tolerance_kmol_h",recycle.flow_absolute_tolerance_kmol_h);
        recycle.flow_relative_tolerance=optional_number("recycle.flow_relative_tolerance",recycle.flow_relative_tolerance);
        recycle.pressure_tolerance_Pa=1000*optional_number("recycle.pressure_tolerance_kPa",recycle.pressure_tolerance_Pa/1000);
        recycle.max_iterations=integer(optional_number("recycle.max_iterations",static_cast<double>(recycle.max_iterations)),"recycle.max_iterations");
    }
    if(!values.empty())throw std::runtime_error("Unknown section setting: "+values.begin()->first);
    if(settings.particle_density_kg_m3<=0||settings.void_fraction<0||settings.void_fraction>=1||settings.catalyst_circulation_kg_h<=0||settings.regenerated_coke_wt_percent<0||
       settings.integration.relative_tolerance<=0||settings.integration.absolute_tolerance_kmol_s<=0||settings.integration.minimum_step_m3<=0||settings.integration.initial_step_m3<settings.integration.minimum_step_m3||
       settings.coc_absolute_tolerance_wt_percent<=0||settings.coc_relative_tolerance<0||settings.signed_trace_fraction_limit<0||settings.signed_trace_fraction_limit>1e-4||
       settings.outlet_trace_cleanup_fraction_limit<0||settings.outlet_trace_cleanup_fraction_limit>1e-7)
        throw std::runtime_error("Invalid section controls.");
    return files;
}
std::vector<double> load_molecular_weights(const std::filesystem::path& path,const Network& net) {
    std::ifstream input(path);if(!input)throw std::runtime_error("Cannot read component molecular weights.");
    std::string line;
    if(!std::getline(input,line)||trim(line)!="# CCR_MOLECULAR_WEIGHTS_V1")throw std::runtime_error("Invalid molecular-weight format header.");
    std::map<std::string,double> values;
    while(std::getline(input,line)) {
        line=trim(line.substr(0,line.find('#')));if(line.empty())continue;
        std::istringstream row(line);std::string name,extra;double mw=0;
        if(!(row>>name>>mw)||(row>>extra)||!std::isfinite(mw)||mw<=0||!values.emplace(name,mw).second)throw std::runtime_error("Invalid molecular-weight row.");
    }
    if(input.bad()||values.size()!=net.species.size())throw std::runtime_error("Incomplete molecular-weight data.");
    std::vector<double> result;
    for(const auto& name:net.species) {
        const auto it=values.find(name);if(it==values.end())throw std::runtime_error("Missing molecular weight: "+name);
        result.push_back(it->second);
    }
    return result;
}

SiteActivityLaw load_site_activity_law(const Snapshot& s,int bed) {
    const auto p="RXR"+std::to_string(bed)+".RXACT.BLK.";SiteActivityLaw law;
    law.acid_base=s.value(p+"ACIDACT");law.metal_base=s.value(p+"METALACT");law.metal_multiplier=s.value(p+"METALMULT");
    law.acid_coefficients[0]=s.value(p+"ACIDDEACTINTER");law.metal_coefficients[0]=s.value(p+"METDEACTINTER");
    for(int j=1;j<5;++j) {
        law.acid_coefficients[j]=s.value(p+"ACIDDEACTPOLY"+std::to_string(j));
        law.metal_coefficients[j]=s.value(p+"METDEACTPOLY"+std::to_string(j));
    }
    return law;
}
}
