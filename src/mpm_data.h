#ifndef HAVE_MPM_DATA
#define HAVE_MPM_DATA

#include <json.hpp>

struct DATA
{
  std::vector<double> x;
  std::vector<double> y;
  std::map<std::string, std::vector<double>> dprops;
  std::map<std::string, std::vector<int>> iprops;
  int num_particles;
  struct GridProperties {
    int nx;
    int ny;
    double hx;
    double hy;
  } grid_properties;

  DATA (const char* filename);

};

inline void
from_json (const nlohmann::json &j, DATA &d)
{
  j.at("num_particles").get_to(d.num_particles);
  j.at("x").get_to(d.x);
  j.at("y").get_to(d.y);
  j.at("dprops").get_to(d.dprops);
  j.at("iprops").get_to(d.iprops);
  j.at("grid_properties").at("nx").get_to(d.grid_properties.nx);
  j.at("grid_properties").at("ny").get_to(d.grid_properties.ny);
  j.at("grid_properties").at("hx").get_to(d.grid_properties.hx);
  j.at("grid_properties").at("hy").get_to(d.grid_properties.hy);
}

inline DATA::DATA (const char* filename) {
  nlohmann::json json;
  std::ifstream json_file (filename);
  json_file>>json;
  json_file.close ();
  json.get_to (*this);
};

#endif
