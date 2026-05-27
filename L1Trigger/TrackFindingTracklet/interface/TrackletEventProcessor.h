// TrackletEventProcessor: Class responsible for the main event processing for the tracklet algorithm
#ifndef L1Trigger_TrackFindingTracklet_interface_TrackletEventProcessor_h
#define L1Trigger_TrackFindingTracklet_interface_TrackletEventProcessor_h

#include "L1Trigger/TrackFindingTracklet/interface/Timer.h"
#include "DataFormats/L1TrackTrigger/interface/L1StubTriplet.h"

#include <map>
#include <memory>
#include <vector>
#include <deque>
#include <string>

namespace trklet {

  class Settings;
  class SLHCEvent;
  class Globals;
  class Sector;
  class HistBase;
  class Track;
  class StubStreamData;
  class Setup;

  class TrackletEventProcessor {
  public:
    TrackletEventProcessor();

    ~TrackletEventProcessor();

    void init(Settings const& theSettings, const Setup* setup = nullptr);

    void event(SLHCEvent& ev,
               std::vector<std::vector<std::string>>& streamsTrackRaw,
               std::vector<std::vector<StubStreamData>>& streamsStubRaw,
               std::vector<std::vector<trklet::StubStreamData>>& streamsAllStubRaw);

    void printSummary();

    const std::vector<Track>& tracks() const { return tracks_; }
    const std::vector<L1StubTriplet>& triplets() const { return foundtriplets_; }
    const std::vector<L1StubTriplet>& acceptedTriplets() const { return acceptedtriplets_; }
   
  private:
    void configure(std::istream& inwire, std::istream& inmem, std::istream& inproc);

    const Settings* settings_{nullptr};

    std::unique_ptr<Globals> globals_;

    std::unique_ptr<Sector> sector_;

    HistBase* histbase_{};

    int eventnum_ = {0};

    Timer cleanTimer_;
    Timer addStubTimer_;
    Timer InputRouterTimer_;
    Timer VMRouterTimer_;
    Timer TPTimer_;
    Timer TPDTimer_;
    Timer PCTimer_;
    Timer VMSMERTimer_;
    Timer MPTimer_;
    Timer FTTimer_;
    Timer PDTimer_;

    std::vector<Track> tracks_;
    std::vector<L1StubTriplet> foundtriplets_;
    std::vector<L1StubTriplet> acceptedtriplets_;    
  };

};  // namespace trklet
#endif
