#include <InputAlgorithm_TOF2026.h>
#include <UTIL/PIDHandler.h>
#include <math.h>

using namespace lcio;

namespace cpid {

InputAlgorithm_TOF2026 anInputAlgorithm_TOF2026;

InputAlgorithm_TOF2026::InputAlgorithm_TOF2026() : InputAlgorithm("TOF2026") { _description = "Returns TOF mass of PFO"; }

std::vector<std::string> InputAlgorithm_TOF2026::init(const std::vector<float>& inparF,
                                                     const std::vector<std::string>& inparS) {
  print_init(inparF, inparS);

  if (inparS.size() > 0) {
    _TrLAlgoName = inparS[0];
    _TOFAlgoName = inparS[1];
  }
  else {
    sloE << _algoName << ": too few (<1) string parameters! TOFAlgoName not specified in TOF::init." << std::endl;
    throw std::runtime_error("parameters error");
  }
  if (inparS.size() > 2)
    _ParameterNames.push_back(inparS[2]);
  else
    _ParameterNames.push_back("trackLengthToEcal");
  if (inparS.size() > 3)
      _ParameterNames.push_back(inparS[3]);
  else
    _ParameterNames.push_back("momentumHMToEcal");
  if (inparS.size() > 4)
      _ParameterNames.push_back(inparS[4]);
  else
    _ParameterNames.push_back("timeOfFlight");

  std::vector<std::string> obsNames{"mass2"};
  return obsNames;
}

std::vector<std::pair<float, float>> InputAlgorithm_TOF2026::extractObservables(ReconstructedParticleImpl* pfo,
                                                                               LCCollection* col_pfo, int) {

  // sloM << " IA_TOF::exObs called " << std::endl;

  std::vector<std::pair<float, float>> obsValues;

  PIDHandler PIDHan(col_pfo);
  // sloM << " IA_TOF::exObs - PID handled " << std::endl;

  int TrLAlgoID = PIDHan.getAlgorithmID(_TrLAlgoName);
  int TOFAlgoID = PIDHan.getAlgorithmID(_TOFAlgoName);
  // sloM << " IA_TOF::exObs - TOF Algo ID read" << std::endl;
  int TrLParaID_length = PIDHan.getParameterIndex(TrLAlgoID, _ParameterNames[0]);
  int TrLParaID_mom = PIDHan.getParameterIndex(TrLAlgoID, _ParameterNames[1]);
  int TOFParaID_time = PIDHan.getParameterIndex(TOFAlgoID, _ParameterNames[2]);
  // sloM << " IA_TOF::exObs - TOF IDs set " << std::endl;

  // ReconstructedParticleImpl* mypfo = dynamic_cast<ReconstructedParticleImpl*>(pfo);

  const ParticleID& TrLPID = PIDHan.getParticleID(pfo, TrLAlgoID);
  const FloatVec& TrLParams = TrLPID.getParameters();
  const ParticleID& TOFPID = PIDHan.getParticleID(pfo, TOFAlgoID);
  const FloatVec& TOFParams = TOFPID.getParameters();
  // sloM << " IA_TOF::exObs - PID read " << std::endl;

  if (int(TrLParams.size()) > std::max(TrLParaID_length, TrLParaID_mom) && int(TOFParams.size()) > TOFParaID_time) {
    float TrackLength = TrLParams[TrLParaID_length];
    float TOFbeta = (TrackLength / TOFParams[TOFParaID_time]) / 299.8;
    float TOFmom = TrLParams[TrLParaID_mom];
    float TOFmass2 = (1 / TOFbeta / TOFbeta > 1) ? TOFmom * TOFmom * (1 / TOFbeta / TOFbeta - 1) : -1;
    if (isnan(TOFmass2) || isinf(TOFmass2))
      TOFmass2 = -1;
    obsValues.push_back(std::pair<float, float>{TOFmass2, 0});
  } else
    obsValues.push_back(std::pair<float, float>{-1, -1});

  // sloM << " IA_TOF::exObs obsValues: " << obsValues[0].first << " " << obsValues[0].second << std::endl;

  return obsValues;
}

} // namespace cpid
