#ifndef StaveController_h
#define StaveController_h

#include "eudaq/Configuration.hh"

#include "TAlpide.h"
#include "TReadoutBoardMOSAIC.h"

struct StaveController {
  StaveController() = default;

  // configurations
  TBoardConfigMOSAIC *mosaicConf;
  std::map<std::uint8_t, TChipConfig *> chipConfs;

  // hardware classes
  TReadoutBoardMOSAIC *mosaic;
  std::map<std::uint8_t, TAlpide *> chips;

  std::uint8_t staveId = 0;

  std::string staveStatsDir = "";

  std::string chipPixelMaskFile = "";

  // configuration methods
  void setupMosaic(const std::string &confDir);
  void setupChips(const std::string &confDir);
  void setupChipConf(const eudaq::Configuration &chipConf, std::uint8_t chipId);

  // bad pixels masking
  void configBadPixels(const std::string &path);

private:
  const int RCVMAP[9] = {3, 5, 7, 8, 6, 4, 2, 1, 0};
};

#endif
