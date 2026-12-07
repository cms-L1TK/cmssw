#include "L1Trigger/TrackFindingTracklet/interface/KalmanFilter.h"

#include <numeric>
#include <algorithm>
#include <iterator>
#include <deque>
#include <vector>
#include <set>
#include <cmath>

namespace trklet {

  KalmanFilter::KalmanFilter(const Setup* setup,
                             const DataFormats* dataFormats,
                             KalmanFilterFormats* kalmanFilterFormats,
                             int region)
      : setup_(setup),
        dataFormats_(dataFormats),
        kalmanFilterFormats_(kalmanFilterFormats),
        region_(region),
        finals_(setup_->kfNumLayers() - setup_->kfMinLayers() + 1),
        layer_(0) {}

  // read in and organize input tracks and stubs
  void KalmanFilter::consume(const tt::StreamsTrack& streamsTrack, const tt::StreamsStub& streamsStub) {
    auto toIndex = [this](int layerId) { return layerId - (layerId < 10 ? 1 : 5); };
    auto accT = [](int sum, const tt::FrameTrack& f) { return sum + (f.first.isNull() ? 0 : 1); };
    auto accS = [](int sum, const tt::FrameStub& f) { return sum + (f.first.isNull() ? 0 : 1); };
    const int offset = region_ * setup_->drNumLayers();
    const tt::StreamTrack& streamTrack = streamsTrack[region_];
    const int numTracks = std::accumulate(streamTrack.begin(), streamTrack.end(), 0, accT);
    int numStubs(0);
    for (int layer = 0; layer < setup_->drNumLayers(); layer++) {
      const tt::StreamStub& streamStub = streamsStub[offset + layer];
      numStubs += std::accumulate(streamStub.begin(), streamStub.end(), 0, accS);
    }
    tracksDR_.reserve(numTracks);
    stubs_.reserve(numStubs);
    int trackId(0);
    const int size = streamTrack.size();
    for (int frame = 0; frame < size; frame++) {
      const tt::FrameTrack& frameTrack = streamTrack[frame];
      if (frameTrack.first.isNull()) {
        stream_.push_back(nullptr);
        continue;
      }
      tracksDR_.emplace_back(frameTrack, dataFormats_);
      const int seedType = tracksDR_.back().seedType();
      const std::vector<int>& layersSeed = setup_->tbSeedLayers(seedType);
      const std::vector<int>& layersProj = setup_->tbProjectionLayers(seedType);
      std::vector<Stub*> seed;
      seed.reserve(setup_->kfNumSeed());
      for (int layer : layersSeed) {
        const int index = toIndex(layer);
        const tt::FrameStub& frameStub = streamsStub[offset + index][frame];
        const trackerDTC::SensorModule* sm = setup_->sensorModule(frameStub.first);
        const int reduced = sm->layerIdReduced();
        stubs_.emplace_back(kalmanFilterFormats_, frameStub, reduced);
        seed.push_back(&stubs_.back());
      }
      std::vector<Stub*> proj;
      proj.reserve(setup_->kfNumProj());
      for (int layer : layersProj) {
        const int index = toIndex(layer);
        const tt::FrameStub& frameStub = streamsStub[offset + index][frame];
        if (frameStub.first.isNull())
          continue;
        const trackerDTC::SensorModule* sm = setup_->sensorModule(frameStub.first);
        const int reduced = sm->layerIdReduced();
        stubs_.emplace_back(kalmanFilterFormats_, frameStub, reduced);
        proj.push_back(&stubs_.back());
      }
      states_.emplace_back(kalmanFilterFormats_, &tracksDR_.back(), trackId++, seed, proj);
      stream_.push_back(&states_.back());
      if (trackId == setup_->kfMaxTracks())
        break;
    }
  }

  // fill output products
  void KalmanFilter::produce(tt::StreamsStub& streamsStub, tt::StreamsTrack& streamsTrack) {
    // calulcate seed parameter
    if (setup_->simNPar() == 5 && setup_->tbNumSeedingLayers() == 3) // not necessary sim but they removed kfUse5ParameterFit...
      calcSeeds3();   // triplet seeds: ported to Stub*, no fake stub needed?! this is wrooong
    else
      calcSeeds2();   // pair seeds: 4-param, or 5-param with a d0 prior
    // Propagate state to each layer in turn, updating it with all viable stub combinations there, using KF maths
    for (layer_ = 0; layer_ < setup_->kfNumProj(); layer_++) {
      std::deque<State*> stream;
      addLayer(stream);
      if (layer_ < setup_->kfMinLayers() - setup_->kfNumSeed() - 1)
        continue;
      // apply truncation
      if (setup_->enableTruncation() && static_cast<int>(stream.size()) > setup_->numFrames())
        stream.resize(setup_->numFrames());
      // cycle event, remove gaps
      stream.erase(std::remove(stream.begin(), stream.end(), nullptr), stream.end());
      // apply final cuts
      finalize(stream);
    }
    // best track per candidate selection
    accumulator();
    // Transform States into output products
    conv(streamsStub, streamsTrack);
  }

  // apply final cuts
  void KalmanFilter::finalize(const std::deque<State*>& stream) {
    const int index = layer_ - setup_->kfMinLayers() + setup_->kfNumSeed() + 1;
    std::deque<Track>& tracks = finals_[index];
    for (State* state : stream) {
      // pt cut
      const bool validX0 = dataFormats_->format(Variable::inv2R, Process::kf).inRange(state->x0());
      // cut on phi sector boundaries
      const bool validX1 =
          abs(state->x1() + digi(VariableKF::H, setup_->regChosenRofPhi()) * state->x0()) < setup_->regRangePhiT() / 2.;
      // cot cut
      const bool validX2 = dataFormats_->format(Variable::cot, Process::kf).inRange(state->x2());
      // z0 cut
      const bool validX3 = dataFormats_->format(Variable::z0, Process::kf).inRange(state->x3());
      if (!validX0 || !validX1 || !validX2 || !validX3)
        continue;
      const TrackKF trackKF(*state->trackDR(), state->x0(), state->x1(), state->x2(), state->x3());
      tracks.emplace_back(
          state->trackId(), 0, 0, trackKF, std::vector<StubKF>(), std::vector<StubKF*>(setup_->kfNumLayers(), nullptr));
      Track& track = tracks.back();
      track.stubsKF_.reserve(state->hitPattern().count() + setup_->kfNumSeed());
      auto add = [&track, state, this](Stub* stub) {
        const double dPhi = state->x1() + stub->H() * state->x0();
        const double dZ = state->x3() + stub->H() * state->x2();
        const double phi = digi(VariableKF::m0, stub->m0() - dPhi);
        const double z = digi(VariableKF::m1, stub->m1() - dZ);
        track.stubsKF_.emplace_back(stub->stubDR_, stub->H(), phi, z, stub->d0(), stub->d1());
        track.stubs_[stub->layer_] = &track.stubsKF_.back();
        if (std::abs(phi) < stub->d0() && std::abs(z) < stub->d1()) {
          track.numConsistent_++;
          if (stub->stubDR_.frame().first->moduleTypePS())
            track.numConsistentPS_++;
        }
      };
      for (int layer = 0; layer < setup_->kfNumSeed(); layer++)
        add(state->seed(layer));
      for (int layer : state->hitPattern().ids())
        add(state->proj(layer));
      // const TrackKF trackKF(*state->trackDR(), state->x0(), state->x1(), state->x2(), state->x3()); // TODO: add x4
      // finals_.emplace_back(state->trackId(), numConsistent, numConsistentPS, state->x4(), trackKF, stubsKF); // TODO: before we passed -x4?
    }
  }

  // best state selection
  void KalmanFilter::accumulator() {
    // create container of pointer to make sorts less CPU intense
    auto acc = [](int sum, const std::deque<Track>& tracks) { return sum += tracks.size(); };
    const int size = std::accumulate(finals_.begin(), finals_.end(), 0, acc);
    if (size == 0)
      return;
    tracks_.reserve(size);
    for (std::deque<Track>& chan : finals_)
      std::transform(chan.begin(), chan.end(), std::back_inserter(tracks_), [](Track& track) { return &track; });
    // sort in number of stubs
    auto moreStubs = [](Track* lhs, Track* rhs) { return lhs->stubsKF_.size() > rhs->stubsKF_.size(); };
    std::stable_sort(tracks_.begin(), tracks_.end(), moreStubs);
    // sort in number of consistent stubs
    auto moreConsistentLayers = [](Track* lhs, Track* rhs) { return lhs->numConsistent_ > rhs->numConsistent_; };
    std::stable_sort(tracks_.begin(), tracks_.end(), moreConsistentLayers);
    // sort in number of consistent ps stubs
    auto moreConsistentLayersPS = [](Track* lhs, Track* rhs) { return lhs->numConsistentPS_ > rhs->numConsistentPS_; };
    std::stable_sort(tracks_.begin(), tracks_.end(), moreConsistentLayersPS);
    // sort in track id
    auto smallerTrackId = [](Track* lhs, Track* rhs) { return lhs->trackId_ < rhs->trackId_; };
    std::stable_sort(tracks_.begin(), tracks_.end(), smallerTrackId);
    // keep first state (best due to previous sorts) per track id
    auto sameTrack = [](Track* lhs, Track* rhs) { return lhs->trackId_ == rhs->trackId_; };
    tracks_.erase(std::unique(tracks_.begin(), tracks_.end(), sameTrack), tracks_.end());
    // add gaps
    for (int iTrk = 0; iTrk <= tracks_.back()->trackId_; iTrk++)
      if (tracks_[iTrk]->trackId_ != iTrk)
        tracks_.insert(std::next(tracks_.begin(), iTrk), nullptr);
  }

  // Transform States into output products
  void KalmanFilter::conv(tt::StreamsStub& streamsStub, tt::StreamsTrack& streamsTrack) {
    const int offset = region_ * setup_->kfNumLayers();
    tt::StreamTrack& streamTrack = streamsTrack[region_];
    streamTrack.reserve(tracks_.size());
    for (int layer = 0; layer < setup_->kfNumLayers(); layer++)
      streamsStub[offset + layer].reserve(tracks_.size());
    for (Track* track : tracks_) {
      if (!track) {
        streamTrack.emplace_back();
        for (int layer = 0; layer < setup_->kfNumLayers(); layer++)
          streamsStub[offset + layer].emplace_back();
        continue;
      }
      streamTrack.emplace_back(track->trackKF_.frame());
      int index(offset);
      for (StubKF* stub : track->stubs_)
        streamsStub[index++].emplace_back(stub ? stub->frame() : tt::FrameStub());
    }
  }

  // calculates the helix params & their cov. matrix from a pair of stubs
  void KalmanFilter::calcSeeds2() {
    auto update = [this](Stub* s) {
      updateRangeActual(VariableKF::m0, s->m0());
      updateRangeActual(VariableKF::m1, s->m1());
      updateRangeActual(VariableKF::d0, s->d0());
      updateRangeActual(VariableKF::d1, s->d1());
      updateRangeActual(VariableKF::v0, s->v0());
      updateRangeActual(VariableKF::v1, s->v1());
      updateRangeActual(VariableKF::H, s->H());
    };
    for (State*& state : stream_) {
      if (!state)
        continue;
      Stub* s1 = state->seed(1);
      Stub* s0 = state->seed(0);
      update(s0);
      update(s1);
      const double dH = digi(VariableKF::dH, s1->H() - s0->H());
      const double invdH = digi(VariableKF::invdH, 1.0 / dH);
      const double invdH2 = digi(VariableKF::invdH2, 1.0 / dH / dH);
      const double H12 = digi(VariableKF::H2, s1->H() * s1->H());
      const double H02 = digi(VariableKF::H2, s0->H() * s0->H());
      const double H1m0 = digi(VariableKF::Hm0, s1->H() * s0->m0());
      const double H0m1 = digi(VariableKF::Hm0, s0->H() * s1->m0());
      const double H3m2 = digi(VariableKF::Hm1, s1->H() * s0->m1());
      const double H2m3 = digi(VariableKF::Hm1, s0->H() * s1->m1());
      const double H1v0 = digi(VariableKF::Hv0, s1->H() * s0->v0());
      const double H0v1 = digi(VariableKF::Hv0, s0->H() * s1->v0());
      const double H3v2 = digi(VariableKF::Hv1, s1->H() * s0->v1());
      const double H2v3 = digi(VariableKF::Hv1, s0->H() * s1->v1());
      const double H12v0 = digi(VariableKF::H2v0, H12 * s0->v0());
      const double H02v1 = digi(VariableKF::H2v0, H02 * s1->v0());
      const double H32v2 = digi(VariableKF::H2v1, H12 * s0->v1());
      const double H22v3 = digi(VariableKF::H2v1, H02 * s1->v1());
      const double x0 = digi(VariableKF::x0, (s1->m0() - s0->m0()) * invdH);
      const double x2 = digi(VariableKF::x2, (s1->m1() - s0->m1()) * invdH);
      const double x1 = digi(VariableKF::x1, (H1m0 - H0m1) * invdH);
      const double x3 = digi(VariableKF::x3, (H3m2 - H2m3) * invdH);
      const double C00 = digi(VariableKF::C00, (s1->v0() + s0->v0()) * invdH2);
      const double C22 = digi(VariableKF::C22, (s1->v1() + s0->v1()) * invdH2);
      const double C01 = -digi(VariableKF::C01, (H1v0 + H0v1) * invdH2);
      const double C23 = -digi(VariableKF::C23, (H3v2 + H2v3) * invdH2);
      const double C11 = digi(VariableKF::C11, (H12v0 + H02v1) * invdH2);
      const double C33 = digi(VariableKF::C33, (H32v2 + H22v3) * invdH2);
      // check x ranges
      if (inRange(VariableKF::x0, x0) && inRange(VariableKF::x1, x1) && inRange(VariableKF::x2, x2) &&
          inRange(VariableKF::x3, x3)) {
        const double x4 = 0.;
        const double C44 = digi(VariableKF::C44, kalmanFilterFormats_->d0PriorVariance()); // non-zero for 5-param fit, zero for 4-param fit
        const double C40 = digi(VariableKF::C44, kalmanFilterFormats_->d0PriorVariance());
        const double C41 = digi(VariableKF::C44, kalmanFilterFormats_->d0PriorVariance());
        // create updated state
        states_.emplace_back(State(state, {x0, x1, x2, x3, x4, C00, C11, C22, C33, C01, C23, C40, C41, C44}));
        state = &states_.back();
        updateRangeActual(VariableKF::invdH, invdH);
        updateRangeActual(VariableKF::invdH2, invdH2);
        updateRangeActual(VariableKF::Hv0, H1v0);
        updateRangeActual(VariableKF::Hv0, H0v1);
        updateRangeActual(VariableKF::Hv1, H3v2);
        updateRangeActual(VariableKF::Hv1, H2v3);
        updateRangeActual(VariableKF::H2v0, H12v0);
        updateRangeActual(VariableKF::H2v0, H02v1);
        updateRangeActual(VariableKF::H2v1, H32v2);
        updateRangeActual(VariableKF::H2v1, H22v3);
        updateRangeActual(VariableKF::x0, x0);
        updateRangeActual(VariableKF::x1, x1);
        updateRangeActual(VariableKF::x2, x2);
        updateRangeActual(VariableKF::x3, x3);
        updateRangeActual(VariableKF::x4, x4);
        updateRangeActual(VariableKF::C00, C00);
        updateRangeActual(VariableKF::C01, C01);
        updateRangeActual(VariableKF::C11, C11);
        updateRangeActual(VariableKF::C22, C22);
        updateRangeActual(VariableKF::C23, C23);
        updateRangeActual(VariableKF::C33, C33);
        updateRangeActual(VariableKF::C40, C40);
        updateRangeActual(VariableKF::C41, C41);
        updateRangeActual(VariableKF::C44, C44);
      } else
        state = nullptr;
    }
  }

  // calculates the helix params & their cov. matrix from a triplet of stubs
  void KalmanFilter::calcSeeds3() {
    auto update = [this](Stub* s) {
      updateRangeActual(VariableKF::m0, s->m0());
      updateRangeActual(VariableKF::m1, s->m1());
      updateRangeActual(VariableKF::v0, s->v0());
      updateRangeActual(VariableKF::v1, s->v1());
      updateRangeActual(VariableKF::H, s->H());
    };
    for (State*& state : stream_) {
      if (!state)
        continue;
      Stub* s2 = state->seed(2);
      Stub* s1 = state->seed(1);
      Stub* s0 = state->seed(0);
      update(s0);
      update(s1);
      update(s2);

      // Phi plane: 3-point Lagrange interpolation for x0 (inv2R), x1 (phiT), x4 (d0)
      
      // Step 1: dH
      const double dH01 = digi(VariableKF::dH, s1->H() - s0->H());
      const double dH02 = digi(VariableKF::dH, s2->H() - s0->H());
      const double dH12 = digi(VariableKF::dH, s2->H() - s1->H());
      updateRangeActual(VariableKF::dH, dH01);
      updateRangeActual(VariableKF::dH, dH02);
      updateRangeActual(VariableKF::dH, dH12);

      // Step 2: dHdH
      const double dHdH0 = digi(VariableKF::dHdH, dH01 * dH02);
      const double dHdH1 = digi(VariableKF::dHdH, -dH01 * dH12);
      const double dHdH2 = digi(VariableKF::dHdH, dH02 * dH12);
      updateRangeActual(VariableKF::dHdH, dHdH0);
      updateRangeActual(VariableKF::dHdH, dHdH1);
      updateRangeActual(VariableKF::dHdH, dHdH2);

      // Step 3: invdHdH
      const double inv_0 = digi(VariableKF::invdHdH, 1. / dHdH0);
      const double inv_1 = digi(VariableKF::invdHdH, 1. / dHdH1);
      const double inv_2 = digi(VariableKF::invdHdH, 1. / dHdH2);
      updateRangeActual(VariableKF::invdHdH, inv_0);
      updateRangeActual(VariableKF::invdHdH, inv_1);
      updateRangeActual(VariableKF::invdHdH, inv_2);

      // Step 4 (could be earlier): sum and products
      const double sum0 = digi(VariableKF::HSum, s1->H() + s2->H()); // for x1_0
      const double sum1 = digi(VariableKF::HSum, s0->H() + s2->H()); // for x1_1
      const double sum2 = digi(VariableKF::HSum, s0->H() + s1->H()); // for x1_2
      const double prod12 = digi(VariableKF::H2, s1->H() * s2->H()); // for x4_0
      const double prod02 = digi(VariableKF::H2, s0->H() * s2->H()); // for x4_1
      const double prod01 = digi(VariableKF::H2, s0->H() * s1->H()); // for x4_2
      updateRangeActual(VariableKF::HSum, sum0);
      updateRangeActual(VariableKF::HSum, sum1);
      updateRangeActual(VariableKF::HSum, sum2);
      updateRangeActual(VariableKF::H2, prod12);
      updateRangeActual(VariableKF::H2, prod02);
      updateRangeActual(VariableKF::H2, prod01);

      // Step 4: x0_i
      const double x0_0 = digi(VariableKF::x0, s0->H() * inv_0);
      const double x0_1 = digi(VariableKF::x0, s1->H() * inv_1);
      const double x0_2 = digi(VariableKF::x0, s2->H() * inv_2);
      updateRangeActual(VariableKF::x0, x0_0);
      updateRangeActual(VariableKF::x0, x0_1);
      updateRangeActual(VariableKF::x0, x0_2);  // TODO: should i make own format for x0_i...?

      // Step 5: x1_i and x4_i
      const double x1_0 = digi(VariableKF::x1i, -x0_0 * sum0);
      const double x1_1 = digi(VariableKF::x1i, -x0_1 * sum1);
      const double x1_2 = digi(VariableKF::x1i, -x0_2 * sum2);
      const double x4_0 = digi(VariableKF::x4i, x0_0 * prod12);
      const double x4_1 = digi(VariableKF::x4i, x0_1 * prod02);
      const double x4_2 = digi(VariableKF::x4i, x0_2 * prod01);
      updateRangeActual(VariableKF::x1i, x1_0);
      updateRangeActual(VariableKF::x1i, x1_1);
      updateRangeActual(VariableKF::x1i, x1_2);
      updateRangeActual(VariableKF::x4i, x4_0);
      updateRangeActual(VariableKF::x4i, x4_1);
      updateRangeActual(VariableKF::x4i, x4_2);

      // Step 6: squares/cross-products of x0_i, x1_i, x4_i
      const double x0Sq_0 = digi(VariableKF::x0Sq, x0_0 * x0_0);
      const double x0Sq_1 = digi(VariableKF::x0Sq, x0_1 * x0_1);
      const double x0Sq_2 = digi(VariableKF::x0Sq, x0_2 * x0_2);
      const double x1Sq_0 = digi(VariableKF::x1Sq, x1_0 * x1_0);
      const double x1Sq_1 = digi(VariableKF::x1Sq, x1_1 * x1_1);
      const double x1Sq_2 = digi(VariableKF::x1Sq, x1_2 * x1_2);
      const double x4Sq_0 = digi(VariableKF::x4Sq, x4_0 * x4_0);
      const double x4Sq_1 = digi(VariableKF::x4Sq, x4_1 * x4_1);
      const double x4Sq_2 = digi(VariableKF::x4Sq, x4_2 * x4_2);
      const double x0x1_0 = digi(VariableKF::x0x1, x0_0 * x1_0);
      const double x0x1_1 = digi(VariableKF::x0x1, x0_1 * x1_1);
      const double x0x1_2 = digi(VariableKF::x0x1, x0_2 * x1_2);
      const double x4x0_0 = digi(VariableKF::x4x0, x4_0 * x0_0);
      const double x4x0_1 = digi(VariableKF::x4x0, x4_1 * x0_1);
      const double x4x0_2 = digi(VariableKF::x4x0, x4_2 * x0_2);
      const double x4x1_0 = digi(VariableKF::x4x1, x4_0 * x1_0);
      const double x4x1_1 = digi(VariableKF::x4x1, x4_1 * x1_1);
      const double x4x1_2 = digi(VariableKF::x4x1, x4_2 * x1_2);
      updateRangeActual(VariableKF::x0Sq, x0Sq_0);
      updateRangeActual(VariableKF::x0Sq, x0Sq_1);
      updateRangeActual(VariableKF::x0Sq, x0Sq_2);
      updateRangeActual(VariableKF::x1Sq, x1Sq_0);
      updateRangeActual(VariableKF::x1Sq, x1Sq_1);
      updateRangeActual(VariableKF::x1Sq, x1Sq_2);
      updateRangeActual(VariableKF::x4Sq, x4Sq_0);
      updateRangeActual(VariableKF::x4Sq, x4Sq_1);
      updateRangeActual(VariableKF::x4Sq, x4Sq_2);
      updateRangeActual(VariableKF::x0x1, x0x1_0);
      updateRangeActual(VariableKF::x0x1, x0x1_1);
      updateRangeActual(VariableKF::x0x1, x0x1_2);
      updateRangeActual(VariableKF::x4x0, x4x0_0);
      updateRangeActual(VariableKF::x4x0, x4x0_1);
      updateRangeActual(VariableKF::x4x0, x4x0_2);
      updateRangeActual(VariableKF::x4x1, x4x1_0);
      updateRangeActual(VariableKF::x4x1, x4x1_1);
      updateRangeActual(VariableKF::x4x1, x4x1_2);

      // Step 6: final calculations
      const double x0 = digi(VariableKF::x0, s0->m0()*x0_0 + s1->m0()*x0_1 + s2->m0()*x0_2);
      const double x1 = digi(VariableKF::x1, s0->m0()*x1_0 + s1->m0()*x1_1 + s2->m0()*x1_2);
      const double x4 = digi(VariableKF::x4, s0->m0()*x4_0 + s1->m0()*x4_1 + s2->m0()*x4_2);

      // Step 7: covariance matrix
      double C00 = digi(VariableKF::C00, s0->v0()*x0Sq_0 + s1->v0()*x0Sq_1 + s2->v0()*x0Sq_2);
      double C01 = digi(VariableKF::C01, s0->v0()*x0x1_0 + s1->v0()*x0x1_1 + s2->v0()*x0x1_2);
      double C11 = digi(VariableKF::C11, s0->v0()*x1Sq_0 + s1->v0()*x1Sq_1 + s2->v0()*x1Sq_2);
      double C40 = digi(VariableKF::C40, s0->v0()*x4x0_0 + s1->v0()*x4x0_1 + s2->v0()*x4x0_2);
      double C41 = digi(VariableKF::C41, s0->v0()*x4x1_0 + s1->v0()*x4x1_1 + s2->v0()*x4x1_2);
      double C44 = digi(VariableKF::C44, s0->v0()*x4Sq_0 + s1->v0()*x4Sq_1 + s2->v0()*x4Sq_2);

      // Z plane: 3-point weighted linear regression for x2 (cot), x3 (zT)

      // Step 1: weights
      const double w0 = digi(VariableKF::w, 1. / s0->v1());
      const double w1 = digi(VariableKF::w, 1. / s1->v1());
      const double w2 = digi(VariableKF::w, 1. / s2->v1());
      updateRangeActual(VariableKF::w, w0);
      updateRangeActual(VariableKF::w, w1);
      updateRangeActual(VariableKF::w, w2);
    
      // Step 1: H_i^2, H_i*m1_i
      const double H2_0 = digi(VariableKF::H2, s0->H() * s0->H());
      const double H2_1 = digi(VariableKF::H2, s1->H() * s1->H());
      const double H2_2 = digi(VariableKF::H2, s2->H() * s2->H());
      const double Hm1_0 = digi(VariableKF::Hm1, s0->H() * s0->m1());
      const double Hm1_1 = digi(VariableKF::Hm1, s1->H() * s1->m1());
      const double Hm1_2 = digi(VariableKF::Hm1, s2->H() * s2->m1());
      updateRangeActual(VariableKF::H2, H2_0);
      updateRangeActual(VariableKF::H2, H2_1);
      updateRangeActual(VariableKF::H2, H2_2);
      updateRangeActual(VariableKF::Hm1, Hm1_0);
      updateRangeActual(VariableKF::Hm1, Hm1_1);
      updateRangeActual(VariableKF::Hm1, Hm1_2);

      // Step 2: W, Wr, Wz single-product sums
      const double W  = digi(VariableKF::w,  w0 + w1 + w2);
      const double Wr = digi(VariableKF::Wr, w0*s0->H() + w1*s1->H() + w2*s2->H());
      const double Wz = digi(VariableKF::Wr, w0*s0->m1()  + w1*s1->m1()  + w2*s2->m1());
      const double Wrr = digi(VariableKF::Wrr, w0*H2_0 + w1*H2_1 + w2*H2_2);
      const double Wrz = digi(VariableKF::Wrr, w0*Hm1_0   + w1*Hm1_1   + w2*Hm1_2);
      updateRangeActual(VariableKF::w, W);
      updateRangeActual(VariableKF::Wr, Wr);
      updateRangeActual(VariableKF::Wr, Wz);
      updateRangeActual(VariableKF::Wrr, Wrr);
      updateRangeActual(VariableKF::Wrr, Wrz);

      // Step 3: dr, invW
      const double dr = digi(VariableKF::dr, W*Wrr - Wr*Wr);
      const double invW  = digi(VariableKF::invW, 1./W);
      updateRangeActual(VariableKF::dr, dr);
      updateRangeActual(VariableKF::invW, invW);

      // step 4 to ...?: invDr, dynamic cancelling for 1/dr, same pattern as invR00/invR11
      const int msbDr = std::max(0, static_cast<int>(std::ceil(std::log2(dr / base(VariableKF::dr)))));
      const int shiftDr = width(VariableKF::dr) - msbDr;
      const double drShifted = dr * std::pow(2., shiftDr);
      const double drRough = digi(VariableKF::drRough, drShifted);
      const double invDrApprox = digi(VariableKF::invDrApprox, 1. / drRough); // should we avoid infinitieisis!??!
      const double invDrCor = digi(VariableKF::invDrCor, 2. - invDrApprox * drShifted);
      const double invDr = digi(VariableKF::invdr, invDrApprox * invDrCor);
      updateRangeActual(VariableKF::drRough, drRough);
      updateRangeActual(VariableKF::invDrApprox, invDrApprox);
      updateRangeActual(VariableKF::invDrCor, invDrCor);
      updateRangeActual(VariableKF::invdr, invDr);

      // Step 3: numerator of x2, kept separate from the *invDr multiply
      const double Zn2 = digi(VariableKF::Zn2, W*Wrz - Wr*Wz);
      updateRangeActual(VariableKF::Zn2, Zn2);

      // Step 5+?: shift to "undo" shifting of invdr
      auto digiShifted = [](double val, double base) { return tt::floor(val / base) * base; };
      const double Zn2Shifted = digiShifted(Zn2 * std::pow(2., shiftDr), base(VariableKF::Zn2Shifted));
      const double WShifted = digiShifted(W * std::pow(2., shiftDr), base(VariableKF::WShifted));
      const double WrShifted = digiShifted(Wr * std::pow(2., shiftDr), base(VariableKF::WrShifted));
      const double WrrShifted = digiShifted(Wrr * std::pow(2., shiftDr), base(VariableKF::WrrShifted));
      updateRangeActual(VariableKF::Zn2Shifted, Zn2Shifted);
      updateRangeActual(VariableKF::WShifted, WShifted);
      updateRangeActual(VariableKF::WrShifted, WrShifted);
      updateRangeActual(VariableKF::WrrShifted, WrrShifted);

      // Step ???: final single-multiply outputs
      const double x2 = digi(VariableKF::x2, Zn2Shifted * invDr);
      double C22 = digi(VariableKF::C22, WShifted * invDr);
      double C23 = -digi(VariableKF::C23, WrShifted * invDr);
      double C33 = digi(VariableKF::C33, WrrShifted * invDr);

      // Step ???: numerator for x3
      const double x3Num = digi(VariableKF::x3Num, Wz - x2*Wr);
      updateRangeActual(VariableKF::x3Num, x3Num);

      // Step ???: x3
      const double x3 = digi(VariableKF::x3, x3Num * invW);

      // Step ???: clamp covariance matrix values to avoid unphysical values
      C00 = std::max(0., C00);
      C11 = std::max(0., C11);
      C22 = std::max(0., C22);
      C33 = std::max(0., C33);
      C01 = clampCorr(C01, C00, C11, base(VariableKF::C01));
      C23 = clampCorr(C23, C22, C33, base(VariableKF::C23));
      C44 = std::max(0., C44);
      C40 = clampCorr(C40, C00, C44, base(VariableKF::C40));
      C41 = clampCorr(C41, C11, C44, base(VariableKF::C41));

      // create updated state
      states_.emplace_back(State(state, {x0, x1, x2, x3, x4, C00, C11, C22, C33, C01, C23, C44, C40, C41}));
      state = &states_.back();

      updateRangeActual(VariableKF::x0, x0);
      updateRangeActual(VariableKF::x1, x1);
      updateRangeActual(VariableKF::x2, x2);
      updateRangeActual(VariableKF::x3, x3);
      updateRangeActual(VariableKF::x4, x4);
      updateRangeActual(VariableKF::C00, C00);
      updateRangeActual(VariableKF::C01, C01);
      updateRangeActual(VariableKF::C11, C11);
      updateRangeActual(VariableKF::C22, C22);
      updateRangeActual(VariableKF::C23, C23);
      updateRangeActual(VariableKF::C33, C33);
      updateRangeActual(VariableKF::C44, C44);
      updateRangeActual(VariableKF::C40, C40);
      updateRangeActual(VariableKF::C41, C41);
    }
  }

  // adds a layer to states
  void KalmanFilter::addLayer(std::deque<State*>& stream) {
    if (stream_.empty())
      return;
    // dynamic state container for clock accurate emulation
    std::deque<State*> streamOutput;
    // Memory stack used to handle combinatorics
    std::deque<State*> stack;
    // each trip corresponds to a f/w clock tick
    // done if no states to process left, taking as much time as needed
    while (!stream_.empty() || !stack.empty()) {
      State* state = pop_front(stream_);
      // Process a combinatoric state if no (non-combinatoric?) state available
      if (!state)
        state = pop_front(stack);
      streamOutput.push_back(state);
      // The remainder of the code in this loop deals with combinatoric states.
      if (state)
        state = state->comb(states_, layer_);
      if (state)
        stack.push_back(state);
    }
    stream_ = streamOutput;
    // Update state with next stub using KF maths
    for (State*& state : stream_)
      if (state && state->hitPattern().test(layer_))
        setup_->simNPar() == 5 ? update5(state) : update4(state); // not necessary sim but they removed kfUse5ParameterFit...
    // extract final states
    for (State*& state : stream_) {
      if (!state) {
        stream.push_back(nullptr);
        continue;
      }
      stream.push_back(state->final(states_, layer_));
      if (stream.back() && state->trackPattern().pmEncode() == layer_)
        state = nullptr;
    }
    // remove all gaps between end and last state
    for (auto it = stream.end(); it != stream.begin();)
      it = (*--it) ? stream.begin() : stream.erase(it);
    for (auto it = stream_.end(); it != stream_.begin();)
      it = (*--it) ? stream_.begin() : stream_.erase(it);
  }

  // updates state for 4 parameter helix
  void KalmanFilter::update4(State*& state) {
    // All variable names & equations come from Fruhwirth KF paper http://dx.doi.org/10.1016/0168-9002%2887%2990887-4", where F taken as unit matrix. Stub uncertainties projected onto (phi,z), assuming no correlations between r-phi & r-z planes.
    Stub* stub = state->proj(layer_);
    // stub phi residual wrt input helix
    const double m0 = stub->m0();
    // stub z residual wrt input helix
    const double m1 = stub->m1();
    // stub projected phi uncertainty squared);
    const double v0 = stub->v0();
    // stub projected z uncertainty squared
    const double v1 = stub->v1();
    // stub radius
    const double H = stub->H();
    updateRangeActual(VariableKF::m0, m0);
    updateRangeActual(VariableKF::m1, m1);
    updateRangeActual(VariableKF::d0, stub->d0());
    updateRangeActual(VariableKF::d1, stub->d1());
    updateRangeActual(VariableKF::v0, v0);
    updateRangeActual(VariableKF::v1, v1);
    updateRangeActual(VariableKF::H, H);
    // helix inv2R
    double x0 = state->x0();
    // helix phi0 wrt region center
    double x1 = state->x1();
    // helix cot(Theta)
    double x2 = state->x2();
    // helix z0
    double x3 = state->x3();
    // cov. matrix
    double C00 = state->C00();
    double C01 = state->C01();
    double C11 = state->C11();
    double C22 = state->C22();
    double C23 = state->C23();
    double C33 = state->C33();
    // stub phi residual wrt current state
    const double r0 = digi(VariableKF::r0, m0 - x1 - x0 * H);
    // stub z residual wrt current state
    const double r1 = digi(VariableKF::r1, m1 - x3 - x2 * H);
    // matrix S = H*C
    const double S00 = digi(VariableKF::S00, C01 + H * C00);
    const double S01 = digi(VariableKF::S01, C11 + H * C01);
    const double S12 = digi(VariableKF::S12, C23 + H * C22);
    const double S13 = digi(VariableKF::S13, C33 + H * C23);
    // Cov. matrix of predicted residuals R = V+HCHt = C+H*St
    const double R00 = digi(VariableKF::R00, v0 + S01 + H * S00);
    const double R11 = digi(VariableKF::R11, v1 + S13 + H * S12);
    // improved dynamic cancelling
    const int msb0 = std::max(0, static_cast<int>(std::ceil(std::log2(R00 / base(VariableKF::R00)))));
    const int msb1 = std::max(0, static_cast<int>(std::ceil(std::log2(R11 / base(VariableKF::R11)))));
    const int shift0 = width(VariableKF::R00) - msb0;
    const int shift1 = width(VariableKF::R11) - msb1;
    const double R00Shifted = R00 * std::pow(2., shift0);
    const double R11Shifted = R11 * std::pow(2., shift1);
    const double R00Rough = digi(VariableKF::R00Rough, R00Shifted);
    const double R11Rough = digi(VariableKF::R11Rough, R11Shifted);
    const double invR00Approx = digi(VariableKF::invR00Approx, 1. / R00Rough);
    const double invR11Approx = digi(VariableKF::invR11Approx, 1. / R11Rough);
    const double invR00Cor = digi(VariableKF::invR00Cor, 2. - invR00Approx * R00Shifted);
    const double invR11Cor = digi(VariableKF::invR11Cor, 2. - invR11Approx * R11Shifted);
    const double invR00 = digi(VariableKF::invR00, invR00Approx * invR00Cor);
    const double invR11 = digi(VariableKF::invR11, invR11Approx * invR11Cor);
    // shift S to "undo" shifting of R
    const double S00Shifted = digi(VariableKF::S00Shifted, S00 * std::pow(2., shift0));
    const double S01Shifted = digi(VariableKF::S01Shifted, S01 * std::pow(2., shift0));
    const double S12Shifted = digi(VariableKF::S12Shifted, S12 * std::pow(2., shift1));
    const double S13Shifted = digi(VariableKF::S13Shifted, S13 * std::pow(2., shift1));
    // Kalman gain matrix K = S*R(inv)
    const double K00 = digi(VariableKF::K00, S00Shifted * invR00);
    const double K10 = digi(VariableKF::K10, S01Shifted * invR00);
    const double K21 = digi(VariableKF::K21, S12Shifted * invR11);
    const double K31 = digi(VariableKF::K31, S13Shifted * invR11);
    // Updated helix params, their cov. matrix
    x0 = digi(VariableKF::x0, x0 + r0 * K00);
    x1 = digi(VariableKF::x1, x1 + r0 * K10);
    x2 = digi(VariableKF::x2, x2 + r1 * K21);
    x3 = digi(VariableKF::x3, x3 + r1 * K31);
    C00 = digi(VariableKF::C00, C00 - S00 * K00);
    C01 = digi(VariableKF::C01, C01 - S01 * K00);
    C11 = digi(VariableKF::C11, C11 - S01 * K10);
    C22 = digi(VariableKF::C22, C22 - S12 * K21);
    C23 = digi(VariableKF::C23, C23 - S13 * K21);
    C33 = digi(VariableKF::C33, C33 - S13 * K31);
    // update variable ranges to tune variable granularity
    updateRangeActual(VariableKF::r0, r0);
    updateRangeActual(VariableKF::r1, r1);
    updateRangeActual(VariableKF::S00, S00);
    updateRangeActual(VariableKF::S01, S01);
    updateRangeActual(VariableKF::S12, S12);
    updateRangeActual(VariableKF::S13, S13);
    updateRangeActual(VariableKF::S00Shifted, S00Shifted);
    updateRangeActual(VariableKF::S01Shifted, S01Shifted);
    updateRangeActual(VariableKF::S12Shifted, S12Shifted);
    updateRangeActual(VariableKF::S13Shifted, S13Shifted);
    updateRangeActual(VariableKF::R00, R00);
    updateRangeActual(VariableKF::R11, R11);
    updateRangeActual(VariableKF::R00Rough, R00Rough);
    updateRangeActual(VariableKF::R11Rough, R11Rough);
    updateRangeActual(VariableKF::invR00Approx, invR00Approx);
    updateRangeActual(VariableKF::invR11Approx, invR11Approx);
    updateRangeActual(VariableKF::invR00Cor, invR00Cor);
    updateRangeActual(VariableKF::invR11Cor, invR11Cor);
    updateRangeActual(VariableKF::invR00, invR00);
    updateRangeActual(VariableKF::invR11, invR11);
    updateRangeActual(VariableKF::K00, K00);
    updateRangeActual(VariableKF::K10, K10);
    updateRangeActual(VariableKF::K21, K21);
    updateRangeActual(VariableKF::K31, K31);
    // check x ranges
    if (inRange(VariableKF::x0, x0) && inRange(VariableKF::x1, x1) && inRange(VariableKF::x2, x2) &&
        inRange(VariableKF::x3, x3)) {
      // create updated state
      states_.emplace_back(State(state, {x0, x1, x2, x3, 0., C00, C11, C22, C33, C01, C23, 0., 0., 0.}));
      state = &states_.back();
      updateRangeActual(VariableKF::x0, x0);
      updateRangeActual(VariableKF::x1, x1);
      updateRangeActual(VariableKF::x2, x2);
      updateRangeActual(VariableKF::x3, x3);
      updateRangeActual(VariableKF::C00, C00);
      updateRangeActual(VariableKF::C01, C01);
      updateRangeActual(VariableKF::C11, C11);
      updateRangeActual(VariableKF::C22, C22);
      updateRangeActual(VariableKF::C23, C23);
      updateRangeActual(VariableKF::C33, C33);
    } else
      state = nullptr;
  }

  // updates state for 5 parameter helix
  void KalmanFilter::update5(State*& state) {
    // All variable names & equations come from Fruhwirth KF paper http://dx.doi.org/10.1016/0168-9002%2887%2990887-4", where F taken as unit matrix. Stub uncertainties projected onto (phi,z), assuming no correlations between r-phi & r-z planes.
    Stub* stub = state->proj(layer_);
    // stub phi residual wrt input helix
    const double m0 = stub->m0();
    // stub z residual wrt input helix
    const double m1 = stub->m1();
    // stub projected phi uncertainty squared);
    const double v0 = stub->v0();
    // stub projected z uncertainty squared
    const double v1 = stub->v1();
    // stub radius
    const double H = stub->H();
    updateRangeActual(VariableKF::m0, m0);
    updateRangeActual(VariableKF::m1, m1);
    updateRangeActual(VariableKF::v0, v0);
    updateRangeActual(VariableKF::v1, v1);
    updateRangeActual(VariableKF::H, H);
    // helix inv2R wrt input helix
    double x0 = state->x0();
    // helix phi at radius ChosenRofPhi wrt input helix
    double x1 = state->x1();
    // helix cot(Theta) wrt input helix
    double x2 = state->x2();
    // helix z at radius chosenRofZ wrt input helix
    double x3 = state->x3();
    // d0
    double x4 = state->x4();
    // cov. matrix
    double C00 = state->C00();
    double C01 = state->C01();
    double C11 = state->C11();
    double C22 = state->C22();
    double C23 = state->C23();
    double C33 = state->C33();
    double C44 = state->C44();
    double C40 = state->C40();
    double C41 = state->C41();

    // Step 1: invert H
    const double invH = digi(VariableKF::invH, 1. / H);

    // stub phi residual wrt current state
    const double r0C = digi(VariableKF::x1, m0 - x1);
    const double r0 = digi(VariableKF::r0, r0C - x0 * H - x4 * invH);
    // stub z residual wrt current state
    const double r1C = digi(VariableKF::x3, m1 - x3);
    const double r1 = digi(VariableKF::r1, r1C - x2 * H);
    // matrix S = H*C
    const double S00 = digi(VariableKF::S00, C01 + H * C00 + C40 * invH);
    const double S01 = digi(VariableKF::S01, C11 + H * C01 + C41 * invH);
    const double S12 = digi(VariableKF::S12, C23 + H * C22);
    const double S13 = digi(VariableKF::S13, C33 + H * C23);
    const double S04 = digi(VariableKF::S04, C41 + H * C40 + C44 * invH);

    // Cov. matrix of predicted residuals R = V+HCHt = V+SHt
    const double R00 = std::max(digi(VariableKF::R00, v0 + S01 + H * S00 + S04 * invH), v0); // clamp it to v0 because somtimes it's negative?
    const double R11 = std::max(digi(VariableKF::R11, v1 + S13 + H * S12), v1); // clamp it to v1 because somtimes it's negative?
    // improved dynamic cancelling for 1/R
    const int msbR00 = std::max(0, static_cast<int>(std::ceil(std::log2(R00 / base(VariableKF::R00)))));
    const int msbR11 = std::max(0, static_cast<int>(std::ceil(std::log2(R11 / base(VariableKF::R11)))));
    const int shiftR00 = width(VariableKF::R00) - msbR00;
    const int shiftR11 = width(VariableKF::R11) - msbR11;
    const double R00Shifted = R00 * std::pow(2., shiftR00);
    const double R11Shifted = R11 * std::pow(2., shiftR11);
    const double R00Rough = digi(VariableKF::R00Rough, R00Shifted);
    const double R11Rough = digi(VariableKF::R11Rough, R11Shifted);
    const double invR00Approx = digi(VariableKF::invR00Approx, 1. / R00Rough);
    const double invR11Approx = digi(VariableKF::invR11Approx, 1. / R11Rough);
    const double invR00Cor = digi(VariableKF::invR00Cor, 2. - invR00Approx * R00Shifted);
    const double invR11Cor = digi(VariableKF::invR11Cor, 2. - invR11Approx * R11Shifted);
    const double invR00 = digi(VariableKF::invR00, invR00Approx * invR00Cor);
    const double invR11 = digi(VariableKF::invR11, invR11Approx * invR11Cor);
    // shift S to "undo" shifting of R
    auto digiShifted = [](double val, double base) { return tt::floor(val / base) * base; };
    const double S00Shifted = digiShifted(S00 * std::pow(2., shiftR00), base(VariableKF::S00Shifted));
    const double S01Shifted = digiShifted(S01 * std::pow(2., shiftR00), base(VariableKF::S01Shifted));
    const double S12Shifted = digiShifted(S12 * std::pow(2., shiftR11), base(VariableKF::S12Shifted));
    const double S13Shifted = digiShifted(S13 * std::pow(2., shiftR11), base(VariableKF::S13Shifted));
    const double S04Shifted = digiShifted(S04 * std::pow(2., shiftR00), base(VariableKF::S04Shifted));

    // Kalman gain matrix K = S*R(inv)
    const double K00 = digi(VariableKF::K00, S00Shifted * invR00);
    const double K10 = digi(VariableKF::K10, S01Shifted * invR00);
    const double K21 = digi(VariableKF::K21, S12Shifted * invR11);
    const double K31 = digi(VariableKF::K31, S13Shifted * invR11);
    const double K40 = digi(VariableKF::K40, S04Shifted * invR00);
    // Updated helix params, their cov. matrix
    x0 = digi(VariableKF::x0, x0 + r0 * K00);
    x1 = digi(VariableKF::x1, x1 + r0 * K10);
    x2 = digi(VariableKF::x2, x2 + r1 * K21);
    x3 = digi(VariableKF::x3, x3 + r1 * K31);
    x4 = digi(VariableKF::x4, x4 + r0 * K40);

    C00 = digi(VariableKF::C00, C00 - S00 * K00); // Approximations causes negatives sometimes...
    C01 = digi(VariableKF::C01, C01 - S01 * K00);
    C11 = digi(VariableKF::C11, C11 - S01 * K10);
    C22 = digi(VariableKF::C22, C22 - S12 * K21);
    C23 = digi(VariableKF::C23, C23 - S13 * K21);
    C33 = digi(VariableKF::C33, C33 - S13 * K31);
    C44 = digi(VariableKF::C44, C44 - S04 * K40);
    C40 = digi(VariableKF::C40, C40 - S04 * K00);
    C41 = digi(VariableKF::C41, C41 - S04 * K10);

    // clamp covariance matrix values to avoid unphysical values
    C00 = std::max(0., C00);
    C11 = std::max(0., C11);
    C22 = std::max(0., C22);
    C33 = std::max(0., C33);
    C01 = clampCorr(C01, C00, C11, base(VariableKF::C01));
    C23 = clampCorr(C23, C22, C33, base(VariableKF::C23));
    C44 = std::max(0., C44);
    C40 = clampCorr(C40, C00, C44, base(VariableKF::C40));
    C41 = clampCorr(C41, C11, C44, base(VariableKF::C41));

    // update variable ranges to tune variable granularity
    updateRangeActual(VariableKF::invH, invH);
    updateRangeActual(VariableKF::r0, r0);
    updateRangeActual(VariableKF::r1, r1);
    updateRangeActual(VariableKF::S00, S00);
    updateRangeActual(VariableKF::S01, S01);
    updateRangeActual(VariableKF::S12, S12);
    updateRangeActual(VariableKF::S13, S13);
    updateRangeActual(VariableKF::S04, S04);
    updateRangeActual(VariableKF::S00Shifted, S00Shifted);
    updateRangeActual(VariableKF::S01Shifted, S01Shifted);
    updateRangeActual(VariableKF::S12Shifted, S12Shifted);
    updateRangeActual(VariableKF::S13Shifted, S13Shifted);
    updateRangeActual(VariableKF::S04Shifted, S04Shifted);
    updateRangeActual(VariableKF::R00, R00);
    updateRangeActual(VariableKF::R11, R11);
    updateRangeActual(VariableKF::R00Rough, R00Rough);
    updateRangeActual(VariableKF::R11Rough, R11Rough);
    updateRangeActual(VariableKF::invR00Approx, invR00Approx);
    updateRangeActual(VariableKF::invR11Approx, invR11Approx);
    updateRangeActual(VariableKF::invR00Cor, invR00Cor);
    updateRangeActual(VariableKF::invR11Cor, invR11Cor);
    updateRangeActual(VariableKF::invR00, invR00);
    updateRangeActual(VariableKF::invR11, invR11);
    updateRangeActual(VariableKF::K00, K00);
    updateRangeActual(VariableKF::K10, K10);
    updateRangeActual(VariableKF::K21, K21);
    updateRangeActual(VariableKF::K31, K31);
    updateRangeActual(VariableKF::K40, K40);
  
    // create updated state
    states_.emplace_back(State(state, {x0, x1, x2, x3, x4, C00, C11, C22, C33, C01, C23, C44, C40, C41}));
    state = &states_.back();
    updateRangeActual(VariableKF::x0, x0);
    updateRangeActual(VariableKF::x1, x1);
    updateRangeActual(VariableKF::x2, x2);
    updateRangeActual(VariableKF::x3, x3);
    updateRangeActual(VariableKF::x4, x4);
    updateRangeActual(VariableKF::C00, C00);
    updateRangeActual(VariableKF::C01, C01);
    updateRangeActual(VariableKF::C11, C11);
    updateRangeActual(VariableKF::C22, C22);
    updateRangeActual(VariableKF::C23, C23);
    updateRangeActual(VariableKF::C33, C33);
    updateRangeActual(VariableKF::C44, C44);
    updateRangeActual(VariableKF::C40, C40);
    updateRangeActual(VariableKF::C41, C41);
  }

  // remove and return first element of deque, returns nullptr if empty
  template <class T>
  T* KalmanFilter::pop_front(std::deque<T*>& ts) const {
    T* t = nullptr;
    if (!ts.empty()) {
      t = ts.front();
      ts.pop_front();
    }
    return t;
  }

  // limits an off-diagonal covariance element by sqrt(cxx*cyy), result on the format grid
  double KalmanFilter::clampCorr(double c, double cxx, double cyy, double b) {
    const double lim = std::sqrt(std::max(0., cxx) * std::max(0., cyy));
    const double a = std::min(std::abs(c), lim);
    const double q = (tt::floor(a / b - 0.5) + 0.5) * b;  // largest bin centre <= a
    return std::copysign(std::max(q, 0.), c);
  }

}  // namespace trklet
