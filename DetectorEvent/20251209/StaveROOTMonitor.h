#ifndef StaveROOTMonitor_h
#define StaveROOTMonitor_h

#include "eudaq/ROOTMonitor.hh"

#include "TCanvas.h"
#include "TH1.h"
#include "TH2.h"

#include <set>
#include <unordered_map>

class StaveROOTMonitor : public eudaq::ROOTMonitor {
public:
  StaveROOTMonitor(const std::string &name, const std::string &runcontrol)
      : eudaq::ROOTMonitor(name, "Stave ROOT monitor", runcontrol) {}

  void AtConfiguration() override;
  void AtEventReception(eudaq::EventSP ev) override;
  void AtRunStop() override;

  static const uint32_t m_dFactory = eudaq::cstr2hash("StaveROOTMonitor");

protected:
  bool m_plotHitMap;
  bool m_plotHitMapInstant;
  bool m_plotPixelOccupancy;
  bool m_plotClusterSize;
  bool m_plotFrameStats;
  bool m_plotClusterSizeGlobal;
  bool m_plotFrameStatsGlobal;
  bool m_plotChipsInEvent;
  bool m_plotAverageDetOccupancy;
  bool m_plotEventProcessingTime;
  bool m_plotTemperature;

private:
  std::uint64_t start;

  TCanvas *canvas;
  std::unordered_map<int, std::unordered_map<int, TH2I *>> m_hitMaps;
  std::unordered_map<int, std::unordered_map<int, TH2I *>> m_hitMapsInstant;

  std::unordered_map<int, std::unordered_map<int, TH1I *>> m_pixelOccupancy;

  std::unordered_map<int, std::unordered_map<int, TH1I *>> m_frameStats;
  std::unordered_map<int, std::unordered_map<int, TH1I *>> m_clusterSizes;

  std::unordered_map<int, TH1I *> m_frameStatsGlobal;
  std::unordered_map<int, TH1I *> m_clusterSizesGlobal;
  std::unordered_map<int, TH1I *> m_chipsInEvent;

  std::unordered_map<int, TH1D *> m_averageDetOccupancy;
  std::unordered_map<int, std::unordered_map<int, std::array<int, 5>>>
      m_runningOccupancy;

  std::unordered_map<int, TH1D *> m_eventProcessingTime;

  std::map<int, std::map<int, TH1D *>> m_temperatureHists;
  std::map<int, std::map<int, TH1D *>> m_deltaTemperatureHists;

  std::map<int, std::vector<int>> m_staveToChipIds;

  void bfsClustering(std::vector<std::pair<int, int>> &clusterPixels,
                     std::pair<int, int> &pivot,
                     std::set<std::pair<int, int>> &pixels);

  std::vector<std::tuple<int, int, int>>
  getClusters(std::set<std::pair<int, int>> &hits);

  int m_eventCounter;

  std::mutex mtx;
};

namespace {
  auto mon_rootmon = eudaq::Factory<eudaq::Monitor>::Register<
      StaveROOTMonitor, const std::string &, const std::string &>(
      StaveROOTMonitor::m_dFactory);
}

#endif
