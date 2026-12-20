#ifndef InputAlgorithm_TOF2026_h
#define InputAlgorithm_TOF2026_h 1

#include <InputAlgorithm.h>

using namespace lcio;
namespace cpid {

class InputAlgorithm_TOF2026 : public InputAlgorithm {

public:
  InputAlgorithm_TOF2026(const InputAlgorithm_TOF2026&) = delete;

  InputAlgorithm_TOF2026& operator=(const InputAlgorithm_TOF2026&) = delete;

  virtual ~InputAlgorithm_TOF2026() = default;

  InputAlgorithm_TOF2026();

  virtual InputAlgorithm_TOF2026* newAlgorithm() { return new InputAlgorithm_TOF2026; }

  virtual std::vector<std::string> init(const std::vector<float>& inparF, const std::vector<std::string>& inparS);

  // The work horse
  virtual std::vector<std::pair<float, float>> extractObservables(ReconstructedParticleImpl* pfo, LCCollection* pfo_col,
                                                                  int PDG);

private:
  std::string _TrLAlgoName{}; // track length algortihm
  std::string _TOFAlgoName{};
  std::vector<std::string> _ParameterNames{};
};

} // end namespace cpid

#endif
