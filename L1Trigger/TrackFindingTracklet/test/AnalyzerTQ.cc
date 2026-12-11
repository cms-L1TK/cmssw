#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Run.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/Utilities/interface/EDGetToken.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"

#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "SimDataFormats/Associations/interface/TTTypes.h"
#include "SimDataFormats/Associations/interface/StubAssociation.h"
#include "L1Trigger/TrackTrigger/interface/Associator.h"
#include "L1Trigger/TrackFindingTracklet/interface/DataFormats.h"
#include "SimDataFormats/Associations/interface/TTTrackAssociationMap.h"

#include "L1Trigger/TrackFindingTracklet/interface/TrackQuality.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <TProfile.h>
#include <TTree.h>
#include <TH1F.h>

#include <vector>
#include <algorithm>
#include <array>
#include <deque>
#include <tuple>
#include <map>
#include <set>
#include <cmath>
#include <numeric>
#include <sstream>

namespace trklet {

  namespace {
    // Internal digitisation used by ProducerTQ::beginRun before computing the TQ chi2 increments.
    TrackQuality::InternalFormats chi2Formats(const DataFormats& df) {
      const auto squaredResidual = [](const DataFormat& residual) {
        return DataFormat(false, 2 * residual.width(), std::pow(residual.base(), 2), std::pow(residual.range(), 2) / 4.);
      };
      const auto inverseVariance = [](const DataFormat& uncertainty, int width) {
        const double base = std::pow(uncertainty.base(), -2);
        const double levels = std::pow(2, width);
        const double range = base * levels / (levels - 1);
        const int shift = tt::ilog2(range / base) - width;
        return DataFormat(false, width, base * std::pow(2, shift), range);
      };
      return {squaredResidual(df.format(Variable::phi, Process::kf)),
              squaredResidual(df.format(Variable::z, Process::kf)),
              inverseVariance(df.format(Variable::dPhi, Process::kf), df.setup()->tqWidthInvV0()),
              inverseVariance(df.format(Variable::dZ, Process::kf), df.setup()->tqWidthInvV1())};
    }
  }  // namespace

  /*! \class  trklet::AnalyzerTQ
   *  \brief  Class to analyze emulated Track Quality
   *  \author Thomas Schuh
   *  \date   2025, Aug
   */
  class AnalyzerTQ : public edm::one::EDAnalyzer<edm::one::WatchRuns, edm::one::SharedResources> {
  public:

    AnalyzerTQ(const edm::ParameterSet& iConfig);
    void beginJob() override;
    void beginRun(const edm::Run&, const edm::EventSetup&) override {}
    void analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) override;
    void endRun(const edm::Run& iEvent, const edm::EventSetup& iSetup) override {}
    void endJob() override;

  private:

    // ED input token of stubs
    edm::EDGetTokenT<tt::StreamsStub> edGetTokenStubs_;
    // ED input token of tracks
    edm::EDGetTokenT<tt::StreamsTrack> edGetTokenTracks_;
    // ED input token of KF metadata
    edm::EDGetTokenT<tt::StreamsTrack> edGetTokenMetadata_;
    // ED output token for stub association for fake rate
    edm::EDGetTokenT<tt::StubAssociation> edGetTokenFake_;
    // ED output token for stub association for tracking efficiency
    edm::EDGetTokenT<tt::StubAssociation> edGetTokenEff_;
    // Associator token
    edm::ESGetToken<tt::Associator, trackerDTC::SetupRcd> esGetTokenAssociator_;
    // Setup token
    edm::ESGetToken<Setup, trackerDTC::SetupRcd> esGetTokenSetup_;
    // DataFormats token
    edm::ESGetToken<DataFormats, trackerDTC::SetupRcd> esGetTokenDataFormats_;
    // Truth association for the final TFP TTTracks.
    edm::EDGetTokenT<TTTrackAssociationMap<Ref_Phase2TrackerDigi_>> ttTrackMCTruthToken_;
    // TTTracks Token
    edm::EDGetTokenT<std::vector<TTTrack<Ref_Phase2TrackerDigi_>>> ttTrackToken_;
    //
    int numMVA_ = 8;
    //
    bool looseMatching_;
    //
    int nEvents_ = 0;
    // Histograms
    std::vector<TProfile*> prof_;
    TH1D* BDTScoreHist_Real;
    TH1D* BDTScoreHist_Fake;
    // printout
    std::stringstream log_;
    // private
    edm::InputTag MCTruthTrackInputTag;
    edm::InputTag L1TrackInputTag;
    // tree
    bool training_run;
    bool evaluation_run;
    TTree* tree_;
    // Five fixed-point inputs in decision_function order.
    std::vector<double> trk_tq_feature_1;
    std::vector<double> trk_tq_feature_2;
    std::vector<double> trk_tq_feature_3;
    std::vector<double> trk_tq_feature_4;
    std::vector<double> trk_tq_feature_5;
    std::vector<int>    trk_nGaps, trk_nStubs, trk_index, trk_genuine;
    std::vector<std::vector<int>> trk_stub_layer;
    std::vector<std::vector<double>> trk_stub_chi20, trk_stub_chi21;
    // L1 Track Attributes
    std::vector<int>    trk_hitpattern;
    std::vector<double> trk_pt;
    std::vector<double> trk_z0;
    std::vector<double> trk_eta;
    std::vector<double> trk_tanL;
    std::vector<double> trk_phi;
    std::vector<double> trk_chi2bend;
    std::vector<int>    trk_matched_to_tp;
    std::vector<int>    trk_matchedtp_pdgid;
    std::vector<int>    trk_num_iterations;
    std::vector<double> trk_matchtp_pt;
    std::vector<double> trk_matchtp_eta;
    std::vector<double> trk_matchtp_phi;
    std::vector<double> trk_matchtp_z0;
    std::vector<double> trk_matchtp_tanL;
    // Indexed by zero-based reduced KF layer ID.
    std::array<std::vector<double>, 7> trk_chi20_layers, trk_chi21_layers, trk_bend_layers;

    // private helper methods
    std::vector<TTStubRef> getStubRefs(int region, int frame, int numRegions, const tt::StreamsStub& streamsStub);
    void clearTrackBranches();
  };

  AnalyzerTQ::AnalyzerTQ(const edm::ParameterSet& iConfig)
      : looseMatching_(iConfig.getParameter<bool>("LooseMatching")) {
    L1TrackInputTag = iConfig.getParameter<edm::InputTag>("L1TrackInputTag");
    MCTruthTrackInputTag = iConfig.getParameter<edm::InputTag>("MCTruthTrackInputTag");
    training_run = iConfig.getParameter<bool>("TrainingMode");
    evaluation_run = iConfig.getParameter<bool>("EvaluationMode");
    usesResource("TFileService");
    // book in- and output ED products
    const std::string& labelKF = iConfig.getParameter<std::string>("OutputLabelKF");
    const std::string& labelTQ = iConfig.getParameter<std::string>("OutputLabelTQ");
    const std::string& branchStubs = iConfig.getParameter<std::string>("BranchStubs");
    const std::string& branchTracks = iConfig.getParameter<std::string>("BranchTracks");
    edGetTokenStubs_ = consumes(edm::InputTag(labelKF, branchStubs));
    edGetTokenTracks_ = consumes(edm::InputTag(labelTQ, branchTracks));
    if (training_run && iConfig.existsAs<std::string>("BranchMetadata"))
      edGetTokenMetadata_ = consumes(edm::InputTag(labelKF, iConfig.getParameter<std::string>("BranchMetadata")));
    const std::string& labelMC = iConfig.getParameter<std::string>("LabelMC");
    const std::string& branchFake = iConfig.getParameter<std::string>("BranchFake");
    const std::string& branchEff = iConfig.getParameter<std::string>("BranchEff");
    edGetTokenFake_ = consumes(edm::InputTag(labelMC, branchFake));
    edGetTokenEff_ = consumes(edm::InputTag(labelMC, branchEff));
    if (training_run || evaluation_run) {
      ttTrackToken_ = consumes<std::vector<TTTrack<Ref_Phase2TrackerDigi_>>>(L1TrackInputTag);
      ttTrackMCTruthToken_ = consumes<TTTrackAssociationMap<Ref_Phase2TrackerDigi_>>(MCTruthTrackInputTag);
    }
    // book ES products
    esGetTokenAssociator_ = esConsumes();
    esGetTokenSetup_ = esConsumes();
    esGetTokenDataFormats_ = esConsumes();
    // log config
    log_.setf(std::ios::fixed, std::ios::floatfield);
    log_.precision(4);
  }

  void AnalyzerTQ::beginJob() {
    // book histograms
    edm::Service<TFileService> fs;
    TFileDirectory dir;
    dir = fs->mkdir("TQ");
    BDTScoreHist_Real = dir.make<TH1D>("BDTScoreHist_Real", ";BDT Score;Entries", numMVA_, -0.5, numMVA_ - 0.5);
    BDTScoreHist_Fake = dir.make<TH1D>("BDTScoreHist_Fake", ";BDT Score;Entries", numMVA_, -0.5, numMVA_ - 0.5);
    prof_ = std::vector<TProfile*>(numMVA_);
    for (int mva = 0; mva < numMVA_; mva++) {
      prof_[mva] = dir.make<TProfile>(("Counts for MVA" + std::to_string(mva)).c_str(), ";", 4, 0.5, 4.5);
      prof_[mva]->GetXaxis()->SetBinLabel(1, "All TPs");
      prof_[mva]->GetXaxis()->SetBinLabel(2, "All Tracks");
      prof_[mva]->GetXaxis()->SetBinLabel(3, "Matched to any Tracks");
      prof_[mva]->GetXaxis()->SetBinLabel(4, "Found Perfect TPs");
    }

    if (training_run) {
      tree_ = fs->make<TTree>("TrackQualityAttributes", "Track Quality Analysis");
      // TQ Attributes
      tree_->Branch("trk_feature_1", &trk_tq_feature_1);
      tree_->Branch("trk_feature_2", &trk_tq_feature_2);
      tree_->Branch("trk_feature_3", &trk_tq_feature_3);
      tree_->Branch("trk_feature_4", &trk_tq_feature_4);
      tree_->Branch("trk_feature_5", &trk_tq_feature_5);
      tree_->Branch("trk_stub_layer", &trk_stub_layer);
      tree_->Branch("trk_stub_chi20", &trk_stub_chi20);
      tree_->Branch("trk_stub_chi21", &trk_stub_chi21);
      tree_->Branch("trk_nGaps", &trk_nGaps);
      tree_->Branch("trk_nStubs", &trk_nStubs);
      tree_->Branch("trk_index", &trk_index);
      tree_->Branch("trk_genuine", &trk_genuine);
      // Other L1 Track Attributes
      tree_->Branch("trk_hitpattern", &trk_hitpattern);
      tree_->Branch("trk_pt", &trk_pt);
      tree_->Branch("trk_z0", &trk_z0);
      tree_->Branch("trk_eta", &trk_eta);
      tree_->Branch("trk_tanL", &trk_tanL);
      tree_->Branch("trk_phi", &trk_phi);
      tree_->Branch("trk_chi2bend", &trk_chi2bend);
      tree_->Branch("trk_num_iterations", &trk_num_iterations);
      tree_->Branch("trk_matchtp_eventtype", &trk_matched_to_tp);
      tree_->Branch("trk_matchtp_pdgid", &trk_matchedtp_pdgid);
      tree_->Branch("trk_matchtp_pt", &trk_matchtp_pt);
      tree_->Branch("trk_matchtp_eta", &trk_matchtp_eta);
      tree_->Branch("trk_matchtp_phi", &trk_matchtp_phi);
      tree_->Branch("trk_matchtp_z0", &trk_matchtp_z0);
      tree_->Branch("trk_matchtp_tanL", &trk_matchtp_tanL);
      for (unsigned layer = 0; layer < trk_chi20_layers.size(); ++layer) {
        const auto suffix = std::to_string(layer);
        tree_->Branch(("trk_chi20_layer_" + suffix).c_str(), &trk_chi20_layers[layer]);
        tree_->Branch(("trk_chi21_layer_" + suffix).c_str(), &trk_chi21_layers[layer]);
        tree_->Branch(("trk_bendbe_" + suffix).c_str(), &trk_bend_layers[layer]);
      }
    }
  }

  void AnalyzerTQ::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {

    // read in tracks and stubs products
    const tt::StreamsStub& streamsStub = iEvent.get(edGetTokenStubs_);
    const tt::StreamsTrack& streamsTrack = iEvent.get(edGetTokenTracks_);
    const Setup* setup = &iSetup.getData(esGetTokenSetup_);
    const DataFormats* df = &iSetup.getData(esGetTokenDataFormats_);
    // read in MCTruth
    tt::Associator forFake = iSetup.getData(esGetTokenAssociator_);
    tt::Associator forEff = iSetup.getData(esGetTokenAssociator_);
    forFake.consume(iEvent.get(edGetTokenFake_));
    forEff.consume(iEvent.get(edGetTokenEff_));
    for (TProfile* prof : prof_)
      prof->Fill(1, forEff.numTPs());
    // analyze and associate tracks with TrackingParticles per mva categorie
    for (int mva = 0; mva < numMVA_; mva++) {
      std::set<TPPtr> tpPtrsPerfect;
      int nTracks(0);
      int nMatched(0);
      for (int region = 0; region < setup->sysNumRegion(); region++) {
        const tt::StreamTrack& streamTrack = streamsTrack[region * setup->tqNumChannel() + 1];
        const int numFrames = streamTrack.size();
        for (int frame = 0; frame < numFrames; frame++) {
          if (streamTrack[frame].first.isNull())
            continue;
          const TrackTQ trackTQ(streamTrack[frame], df);
          if (trackTQ.mva() < mva)
            continue;
          nTracks++;
          const auto ttStubRefs = getStubRefs(region, frame, setup->kfNumLayers(), streamsStub);
          const std::vector<TPPtr>& any =
              looseMatching_ ? forFake.associate(ttStubRefs) : forFake.associateFinal(ttStubRefs);
          if (any.empty())
            continue;
          nMatched++;
          const std::vector<TPPtr> perfect = forEff.associateFinal(ttStubRefs);
          tpPtrsPerfect.insert(perfect.begin(), perfect.end());
        }
      }
      prof_[mva]->Fill(2, nTracks);
      prof_[mva]->Fill(3, nMatched);
      prof_[mva]->Fill(4, tpPtrsPerfect.size());
    }

    if (training_run || evaluation_run) {

      const auto& truth = iEvent.get(ttTrackMCTruthToken_);
      const auto tracks = iEvent.getHandle(ttTrackToken_);
      const auto* metadata = edGetTokenMetadata_.isUninitialized() ? nullptr : &iEvent.get(edGetTokenMetadata_);
      const auto internal = chi2Formats(*df);
      const DataFormat& dfChi20 = df->format(Variable::chi20, Process::tq);
      const DataFormat& dfChi21 = df->format(Variable::chi21, Process::tq);
      const DataFormat& dfZ0 = df->format(Variable::z0, Process::tq);
      const DataFormat& dfCot = df->format(Variable::cot, Process::tq);
      // The formatter preserves the ordered stub refs, seed identifiers, and both TQ chi2 words.
      // Consume repeated keys in output order within the same region and eta-sign channel.
      using TrackKey = std::tuple<std::vector<TTStubRef>, unsigned, unsigned, int, bool, int, int, int, int>;
      std::map<TrackKey, std::deque<unsigned>> trackIndices;
      for (unsigned idx = 0; idx < tracks->size(); ++idx) {
        const auto& track = (*tracks)[idx];
        const auto& bins = TTTrack_TrackWord::tqMVABins;
        const int mva = std::find(bins.begin(), bins.end(), track.trkMVA1()) - bins.begin();
        TrackKey key{track.getStubRefs(), track.phiSector(), track.etaSector(), track.trackSeedType(),
                     track.tanL() < 0., dfChi20.integer(track.chi2XY()), dfChi21.integer(track.chi2Z()),
                     track.hitPattern(), mva};
        trackIndices[key].push_back(idx);
      }

      if (training_run) {
        clearTrackBranches();
      }

      for (int region = 0; region < setup->sysNumRegion(); region++) {

        const tt::StreamTrack& streamTrack = streamsTrack[region * setup->tqNumChannel() + 1];
        const auto& streamKF = streamsTrack[region * setup->tqNumChannel()];
        const int numFrames = streamTrack.size();

        for (int frame = 0; frame < numFrames; frame++) {

          if (streamTrack[frame].first.isNull())
            continue;

          const TrackTQ trackTQ(streamTrack[frame], df);
          const TrackKF trackKF(streamKF[frame], df);
          const auto& seed = streamKF[frame].first;
          const auto stubRefs = getStubRefs(region, frame, setup->kfNumLayers(), streamsStub);
          TrackKey key{stubRefs, seed->phiSector(), seed->etaSector(), seed->trackSeedType(),
                       trackKF.cot() < 0., dfChi20.integer(trackTQ.chi20()), dfChi21.integer(trackTQ.chi21()),
                       trackTQ.hitPattern().val(), trackTQ.mva()};
          const auto it = trackIndices.find(key);
          if (it == trackIndices.end() || it->second.empty())
            continue;  // TFP can reject or truncate a TQ candidate.
          const unsigned index = it->second.front();
          it->second.pop_front();
          const edm::Ptr<TTTrack<Ref_Phase2TrackerDigi_>> l1track_ptr(tracks, index);
          const auto& matchedTrack = *l1track_ptr;

          float tmp_trk_pt        = l1track_ptr->pt();
          float tmp_trk_eta       = l1track_ptr->eta();
          float tmp_trk_phi       = l1track_ptr->phi();
          float tmp_trk_z0        = l1track_ptr->z0();
          float tmp_trk_tanL      = l1track_ptr->tanL();
          float tmp_trk_bendchi2  = l1track_ptr->chi2BendRed();
          int   tmp_trk_genuine   = 0;


          int   tmp_matchtp_pdgid = -999;
          float tmp_matchtp_pt    = -999;
          float tmp_matchtp_eta   = -999;
          float tmp_matchtp_phi   = -999;
          float tmp_matchtp_z0    = -999;
          float tmp_matchtp_tanL  = -999;

          if (truth.isGenuine(l1track_ptr))
            tmp_trk_genuine = 1;
          int tmp_matchtp_eventtype = -999;
          if (tmp_trk_genuine) {
            edm::Ptr<TrackingParticle> my_tp = truth.findTrackingParticlePtr(l1track_ptr);
            if (my_tp.isNull()) throw cms::Exception("LogicError") << "Genuine TTTrack has no TrackingParticle";
            int tmp_eventid = my_tp->eventId().event();
            if (tmp_eventid > 0)
              tmp_matchtp_eventtype = 2;
            else
              tmp_matchtp_eventtype = 1;
            tmp_matchtp_pdgid = my_tp->pdgId();
            tmp_matchtp_pt    = my_tp->pt();
            tmp_matchtp_eta   = my_tp->eta();
            tmp_matchtp_phi   = my_tp->phi();
            tmp_matchtp_z0    = my_tp->z0();
            tmp_matchtp_tanL  = my_tp->tanl();
          }

          if (evaluation_run) {
            const float mva = trackTQ.mva();
            if (tmp_matchtp_eventtype != -999) {
              BDTScoreHist_Real->Fill(mva);
            } else {
              BDTScoreHist_Fake->Fill(mva);
            }
          }

          if (training_run) {
            std::array<double, 7> chi20{}, chi21{}, bend{};
            auto& layers = trk_stub_layer.emplace_back();
            auto& increments0 = trk_stub_chi20.emplace_back();
            auto& increments1 = trk_stub_chi21.emplace_back();
            const int offset = region * setup->kfNumLayers();
            for (int slot = 0; slot < setup->kfNumLayers(); ++slot) {
              const auto& input = streamsStub[offset + slot][frame];
              if (input.first.isNull())
                continue;
              const StubKF stub(input, df);
              const double m02 = internal.m02_.digi(std::pow(stub.phi(), 2));
              const double m12 = internal.m12_.digi(std::pow(stub.z(), 2));
              const double invV0 = internal.invV0_.digi(3. / std::pow(stub.dPhi(), 2));
              const double invV1 = internal.invV1_.digi(3. / std::pow(stub.dZ(), 2));
              const double delta0 = dfChi20.limit(dfChi20.digi(m02 * invV0));
              const double delta1 = dfChi21.limit(dfChi21.digi(m12 * invV1));
              layers.push_back(stub.layerId());
              increments0.push_back(delta0);
              increments1.push_back(delta1);
              chi20.at(stub.layerId()) += delta0;
              chi21.at(stub.layerId()) += delta1;
              bend.at(stub.layerId()) = input.first->bendBE();
            }
            const int code0 = dfChi20.integer(dfChi20.limit(std::accumulate(chi20.begin(), chi20.end(), 0.)));
            const int code1 = dfChi21.integer(dfChi21.limit(std::accumulate(chi21.begin(), chi21.end(), 0.)));
            if (code0 != dfChi20.integer(trackTQ.chi20()) || code1 != dfChi21.integer(trackTQ.chi21()))
              throw cms::Exception("LogicError") << "TQ chi2 sum disagrees with output at region " << region
                                                << ", frame " << frame;
            const auto& hitPattern = trackTQ.hitPattern();
            // Mirror the five Fixed values in TrackQuality::produce. The TQ output already carries the reversed mask.
            trk_tq_feature_1.push_back(TrackQuality::toFixed(dfZ0.integer(trackKF.z0())).to_double());
            trk_tq_feature_2.push_back(TrackQuality::toFixed(dfCot.integer(trackKF.cot())).to_double());
            trk_tq_feature_3.push_back(TrackQuality::toFixed(code0).to_double());
            trk_tq_feature_4.push_back(TrackQuality::toFixed(code1).to_double());
            trk_tq_feature_5.push_back(TrackQuality::Fixed(hitPattern.bs().to_ulong()).to_double());
            trk_nGaps.push_back(hitPattern.count(hitPattern.plEncode(), hitPattern.pmEncode(), false));
            trk_nStubs.push_back(stubRefs.size());
            trk_index.push_back(index);
            trk_genuine.push_back(tmp_trk_genuine);
            // Push Other L1 Track Attributes
            trk_hitpattern.push_back(matchedTrack.hitPattern());
            trk_pt.push_back(tmp_trk_pt);
            trk_z0.push_back(tmp_trk_z0);
            trk_eta.push_back(tmp_trk_eta);
            trk_tanL.push_back(tmp_trk_tanL);
            trk_phi.push_back(tmp_trk_phi);
            trk_chi2bend.push_back(tmp_trk_bendchi2);
            trk_num_iterations.push_back(metadata ? static_cast<int>((*metadata)[region][frame].second.to_ullong()) : -1);
            trk_matched_to_tp.push_back(tmp_matchtp_eventtype);
            trk_matchedtp_pdgid.push_back(tmp_matchtp_pdgid);
            trk_matchtp_pt.push_back(tmp_matchtp_pt);
            trk_matchtp_eta.push_back(tmp_matchtp_eta);
            trk_matchtp_phi.push_back(tmp_matchtp_phi);
            trk_matchtp_z0.push_back(tmp_matchtp_z0);
            trk_matchtp_tanL.push_back(tmp_matchtp_tanL);
            for (unsigned layer = 0; layer < chi20.size(); ++layer) {
              trk_chi20_layers[layer].push_back(chi20[layer]);
              trk_chi21_layers[layer].push_back(chi21[layer]);
              trk_bend_layers[layer].push_back(bend[layer]);
            }
          }
        }
      }
    }
    if (training_run) tree_->Fill();
    nEvents_++;
  }

  void AnalyzerTQ::endJob() {
    if (nEvents_ == 0)
      return;
    // printout summary
    log_ << "                         TQ  SUMMARY                         " << std::endl;
    for (int mva = 0; mva < numMVA_; mva++) {
      const double allTracks = prof_[mva]->GetBinContent(2);
      const double allMatched = prof_[mva]->GetBinContent(3);
      const double numPerfect = prof_[mva]->GetBinContent(4);
      const double allTPs = prof_[mva]->GetBinContent(1);
      const double fracFake = (allTracks - allMatched) / allTracks;
      const double effPerfect = numPerfect / allTPs;
      log_ << "mva " << mva << " (effi: " << effPerfect << ", fake rate: " << fracFake << ") numMatched "
           << std::setw(3) << (int)std::round(allMatched) << " numFake " << std::setw(3)
           << (int)std::round(allTracks - allMatched) << std::endl;
    }
    log_ << "=============================================================";
    edm::LogPrint(moduleDescription().moduleName()) << log_.str();
  }

  std::vector<TTStubRef> AnalyzerTQ::getStubRefs(int region, int frame, int numKFLayers, const tt::StreamsStub& streamsStub) {
    const int offset = region * numKFLayers;
    std::vector<TTStubRef> ttStubRefs;
    ttStubRefs.reserve(numKFLayers);
    for (int layer = 0; layer < numKFLayers; layer++) {
      const TTStubRef& ttStubRef = streamsStub[offset + layer][frame].first;
      if (ttStubRef.isNonnull())
        ttStubRefs.push_back(ttStubRef);
    }
    return ttStubRefs;
  }

  void AnalyzerTQ::clearTrackBranches() {
    // TQ Attributes
    trk_tq_feature_1.clear();
    trk_tq_feature_2.clear();
    trk_tq_feature_3.clear();
    trk_tq_feature_4.clear();
    trk_tq_feature_5.clear();
    trk_stub_layer.clear();
    trk_stub_chi20.clear();
    trk_stub_chi21.clear();
    trk_nGaps.clear();
    trk_nStubs.clear();
    trk_index.clear();
    trk_genuine.clear();
    // L1 Track Attributes
    trk_hitpattern.clear();
    trk_pt.clear();
    trk_z0.clear();
    trk_eta.clear();
    trk_tanL.clear();
    trk_phi.clear();
    trk_chi2bend.clear();
    trk_matched_to_tp.clear();
    trk_matchedtp_pdgid.clear();
    trk_num_iterations.clear();
    trk_matchtp_pt.clear();
    trk_matchtp_eta.clear();
    trk_matchtp_phi.clear();
    trk_matchtp_z0.clear();
    trk_matchtp_tanL.clear();
    for (unsigned layer = 0; layer < trk_chi20_layers.size(); ++layer) {
      trk_chi20_layers[layer].clear();
      trk_chi21_layers[layer].clear();
      trk_bend_layers[layer].clear();
    }
  }

}  // namespace trklet

DEFINE_FWK_MODULE(trklet::AnalyzerTQ);
