#ifndef StaveProducer_h
#define StaveProducer_h

#include "eudaq/Producer.hh"

#include "StaveController.h"

#include <mutex>

class TAlpide;

class StaveProducer : public eudaq::Producer {
public:
  struct RoutinesOptions {
    /// Number of sent events before
    /// triggering the data dump
    int eventDumpLimit;
    /// Number of sent events before
    /// triggering the temperature query
    int nEventsTemperatureQuery;
  };

  struct ReadoutOptions {
    /// Tiggered vs continuous mode
    /// of readout
    bool triggered;
    /// Wheter to discard empty chip
    /// events
    bool saveEmptyChip;
    /// Whether to sync with external
    /// timestamp/IDs
    bool syncExternal;
  };

  StaveProducer(const std::string &name, const std::string &runcontrol);
  void DoInitialise() override;
  void DoConfigure() override;
  void DoStartRun() override;
  void DoStopRun() override;
  void DoTerminate() override;
  void DoReset() override;
  void RunLoop() override;

  static const uint32_t id_factory = eudaq::cstr2hash("StaveProducer");

  void trigReadoutLoop();
  void sendMetaEvent(bool is_end_of_run = false);

private:
  bool m_running;
  bool m_configured;

  std::uint64_t m_tempMeasPeriod;

  ReadoutOptions m_readoutOptions;
  RoutinesOptions m_routinesOptions;

  std::uint64_t m_nonEmptyFrames;

  std::mutex m_mtx;

  std::shared_ptr<StaveController> m_staveController;
};

namespace {
  auto dummy0 = eudaq::Factory<eudaq::Producer>::Register<
      StaveProducer, const std::string &, const std::string &>(
      StaveProducer::id_factory);
}

#endif
