#ifndef StaveTTreeDataCollector_h
#define StaveTTreeDataCollector_h

#include "eudaq/DataCollector.hh"

#include "DetectorEvent.h"
#include "circ_buffer.h"

#include "TFile.h"
#include "TTree.h"

#include <omp.h>
#include <unordered_map>

class StaveTTreeDataCollector : public eudaq::DataCollector {
public:
  struct TriggerId {
    std::uint64_t trigN;

    std::uint64_t tsBegin;
    std::uint64_t tsEnd;

    std::uint64_t runId;
  };

  using stave_queue = std::unordered_map<std::uint8_t, std::vector<chip_event>>;
  using trigId_queue = std::unordered_map<std::uint8_t, TriggerId>;

  using eudaq::DataCollector::DataCollector;
  void DoStopRun() override;
  void DoStartRun() override;
  void DoConfigure() override;
  void DoReceive(eudaq::ConnectionSPC id, eudaq::EventSP ev) override;
  void DoTerminate() override;
  void DoReset() override;

  static const uint32_t m_id_factory =
      eudaq::cstr2hash("StaveTTreeDataCollector");

private:
  void DumpFile(bool end_of_run);
  void PrepareFileTree();

  void DumpEventBlock(const std::vector<std::uint64_t>::iterator &oldestEv,
                      std::uint64_t coff);

  /// Constants for data organization
  int m_nStaves;
  int m_minEvToDump;
  double m_fracEvFileSwitchDump;
  bool m_sendEmptyEvents;

  int m_fileCount;
  std::string m_dateTimeFormat;
  std::string m_fileTreePath;
  std::string m_treeName;
  int m_bufSize;
  int m_splitLvl;

  /// Data file parameters
  std::shared_ptr<TFile> m_treeFile;
  std::shared_ptr<TTree> m_dataTree;
  std::shared_ptr<TTree> m_metaTree;

  /// Class to store event data in the tree
  detector_event m_detEv;

  /// Class to store run data in the tree
  run_meta m_runMd;

  /// Buffers to temporary store data and sync chip events
  /// and to keep track of the insertion order
  std::unordered_map<std::uint64_t, stave_queue> m_chipEvBuffer;
  std::unordered_map<std::uint64_t, trigId_queue> m_trigIdBuffer;

  /// Timestamp normalization factor to adjust
  /// tolerance of the event synchronization
  std::uint64_t m_tsNormFactor;
  std::uint64_t m_tsLastArrival;

  std::shared_ptr<circ_buffer<std::uint64_t>> m_evInsOrd;

  std::mutex mtx;

  bool m_trigIdSync;

  bool configured = false;
};

namespace {
  auto dummy0 = eudaq::Factory<eudaq::DataCollector>::Register<
      StaveTTreeDataCollector, const std::string &, const std::string &>(
      StaveTTreeDataCollector::m_id_factory);
}

#endif
