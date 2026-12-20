#include <InputAlgorithm_TOF223.h>
#include <UTIL/PIDHandler.h>
#include <math.h>

using namespace lcio;

namespace cpid {

InputAlgorithm_TOF223 anInputAlgorithm_TOF223;

InputAlgorithm_TOF223::InputAlgorithm_TOF223() : InputAlgorithm("TOF223") { _description = "Returns TOF mass of PFO"; }

std::vector<std::string> InputAlgorithm_TOF223::init(const std::vector<float>& inparF,
                                                     const std::vector<std::string>& inparS) {
  print_init(inparF, inparS);

  if (inparS.size() > 0)
    _TOFAlgoName = inparS[0];
  else {
    sloE << _algoName << ": too few (<1) string parameters! TOFAlgoName not specified in TOF::init." << std::endl;
    throw std::runtime_error("parameters error");
  }

  std::vector<std::string> obsNames{"mass"};
  return obsNames;
}

std::vector<std::pair<float, float>> InputAlgorithm_TOF223::extractObservables(ReconstructedParticleImpl* pfo,
                                                                               LCCollection* col_pfo, int) {

  sloD << " IA_TOF223::exObs called " << std::endl;

  std::vector<std::pair<float, float>> obsValues;

  PIDHandler PIDHan(col_pfo);
  
  int TOFAlgoID = PIDHan.getAlgorithmID(_TOFAlgoName);
  
  int TOFParaID_time = PIDHan.getParameterIndex(TOFAlgoID, "timeOfFlight");
  int TOFParaID_length = PIDHan.getParameterIndex(TOFAlgoID, "trackLength");
  int TOFParaID_mom = PIDHan.getParameterIndex(TOFAlgoID, "momentumHM");
  
  const ParticleID& TOFPID = PIDHan.getParticleID(pfo, TOFAlgoID);
  const FloatVec& TOFParams = TOFPID.getParameters();

  if (int(TOFParams.size()) > TOFParaID_length) {
    float TOFlength = TOFParams[TOFParaID_length];
    float TOFbeta = (TOFlength / TOFParams[TOFParaID_time]) / 299.8;
    float TOFmom = TOFParams[TOFParaID_mom];
    float TOFmass = (1 / TOFbeta / TOFbeta > 1) ? sqrt(TOFmom * TOFmom * (1 / TOFbeta / TOFbeta - 1)) : -1;
    if (isnan(TOFmass) || isinf(TOFmass))
      TOFmass = -1;
    obsValues.push_back(std::pair<float, float>{TOFmass, 0});
  } else
    obsValues.push_back(std::pair<float, float>{-1, -1});

  sloD << " IA_TOF223::exObs obsValues: " << obsValues[0].first << " " << obsValues[0].second << std::endl;

  return obsValues;
}

} // namespace cpid
