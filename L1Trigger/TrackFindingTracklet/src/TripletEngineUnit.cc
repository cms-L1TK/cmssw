#include "L1Trigger/TrackFindingTracklet/interface/TripletEngineUnit.h"
#include "L1Trigger/TrackFindingTracklet/interface/Settings.h"
#include "L1Trigger/TrackFindingTracklet/interface/L1StubTripletBuilder.h"

using namespace trklet;

// TripletEngineUnit
//
// This script sets a processing unit for the TrackletProcessorDisplaced
// based on information from the middle stub and its projections in and out,
// and a new triplet seed is checked and created for each processing step
//
// Author: Claire Savard, Nov. 2024

TripletEngineUnit::TripletEngineUnit(const Settings* const settings,
                                     unsigned int layerdisk1,
                                     unsigned int layerdisk2,
                                     unsigned int layerdisk3,
                                     unsigned int iSeed,
                                     unsigned int iAllStub,
                                     unsigned int nbitsfinephi,
                                     unsigned int nbitsfinephiouterdiff,
                                     unsigned int nbitsfinephiinnerdiff,
                                     const TrackletLUT* pttablemiddle,
                                     const TrackletLUT* pttableouter,
                                     const TrackletLUT* pttablemiddlein,
                                     const TrackletLUT* pttableinner,
                                     const TrackletLUT* pairphiwindow,
                                     std::vector<VMStubsTEMemory*> innervmstubs,
                                     std::vector<VMStubsTEMemory*> outervmstubs,
                                     const std::vector<unsigned int>& innervmrow)
    : innervmstubs_(std::move(innervmstubs)),
      outervmstubs_(std::move(outervmstubs)),
      settings_(settings),
      layerdisk1_(layerdisk1),
      layerdisk2_(layerdisk2),
      layerdisk3_(layerdisk3),
      iSeed_(iSeed),
      iAllStub_(iAllStub),
      nbitsfinephi_(nbitsfinephi),
      nbitsfinephiouterdiff_(nbitsfinephiouterdiff),
      nbitsfinephiinnerdiff_(nbitsfinephiinnerdiff),
      nearfull_(false),
      nmem_out_(0),
      nmem_in_(0),
      istub_out_(0),
      istub_in_(0),
      next_out_(0),
      next_in_(0),
      nstub_out_(0),
      nstub_in_(0),
      outmem_(0),
      inmem_(0),
      nproj_out_(0),
      nproj_in_(0),
      idle_(true),
      pttablemiddle_(pttablemiddle),
      pttableouter_(pttableouter),
      pttablemiddlein_(pttablemiddlein),
      pttableinner_(pttableinner),    
      pairphiwindow_(pairphiwindow),
      candtriplets_(3) {
  // For each third-layer (inner) VM memory: log2 of the number of middle fine-phi bins
  // (nbitsfinephi_ bits per sector) covered by one of its VM bins.
  // innervmrow[i] is the Settings row (0/1/2) that VMRouterCM used to bin memory i
  // (row 1 for the L3L4L2/L5L6L4 third layers, row 2 for the L2L3D1/D1D2L2 ones).
  assert(innervmrow.size() == innervmstubs_.size());
  innervmrow_ = innervmrow;         
  innervmshift_.clear();
  innervmshift_.reserve(innervmrow.size());
  for (unsigned int row : innervmrow) {
    int shift = static_cast<int>(nbitsfinephi_) - static_cast<int>(settings_->nbitsallstubs(layerdisk3_)) -
                static_cast<int>(settings_->nbitsvmte(row, iSeed_));
    assert(shift >= 0);
    innervmshift_.push_back(shift);
  }
}

void TripletEngineUnit::init(const TrpEData& trpdata) {
  trpdata_ = trpdata;
  istub_out_ = 0;
  istub_in_ = 0;
  nproj_out_ = 0;
  nproj_in_ = 0;
  idle_ = false;

  assert(!trpdata_.projbin_out_.empty() && !trpdata_.projbin_in_.empty());
  std::tie(next_out_, outmem_, nstub_out_, phi_out_) = trpdata_.projbin_out_[0];
  std::tie(next_in_, inmem_, nstub_in_, phi_in_) = trpdata_.projbin_in_[0];
}

void TripletEngineUnit::reset() {
  idle_ = true;
  goodtriplet_ = false;
  goodtriplet__ = false;
  candtriplets_.reset();

  n_triplets_tested_= 0;
  n_skipped_bad_= 0;
  n_rej_outer_= 0;
  n_rej_outer_pair_bend_= 0;
  n_rej_pair_= 0;
  n_rej_inner_= 0;
  n_rej_in_mem_pair_ = 0;
  
}

void TripletEngineUnit::step(std::vector<L1StubTriplet>& foundtriplets, unsigned int iSector, int iTC, int count_trpunits) {
  if (goodtriplet__) {
    candtriplets_.store(candtriplet__);
  }

  goodtriplet__ = goodtriplet_;
  candtriplet__ = candtriplet_;

  goodtriplet_ = false;

  if (idle_ || nearfull_) {
    return;
  }

  // index of a projected-stub pt table (TrackletLUT::initTPlut with fillOrig = false)
  //  - projection into a layer      : (idphi << nbend) + bend 
  //  - projection into a disk       : ((((idphi << 3) + ir) << 1) + isPS) << 4) + bend
  auto projPtIndex = [&](int idphi_for_index, unsigned int projlayerdisk, const VMStubTE& vmstub, int ibin, int rzbin) {
    const FPGAWord bend = vmstub.bend();
    if (projlayerdisk < N_LAYER)
      return (idphi_for_index << bend.nbits()) + bend.value();
    constexpr int nprojrbits = 3;  // must match projrbits in TrackletLUT::initTPlut for disk projections
    const int ir = ((ibin & 3) << 1) + ((rzbin & ((1 << NFINERZBITS) - 1)) >> (NFINERZBITS - 1));
    const int ps = vmstub.stub()->isPSmodule() ? 1 : 0;
    return (((((idphi_for_index << nprojrbits) + ir) << 1) + ps) << N_BENDBITS_2S) + bend.value();
  };

  if (!nextGoodInner()) {      // nothing usable left for this outer stub
    advanceOuterStub();
    if (idle_) return;
    if (!nextGoodInner()) {    // every inner stub is bad: no outer stub can make a triplet
      idle_ = true;            // this middle stub is done
      return;
    }
  }
  
  // get inner and outer projected stub for certain next value
  int ibin_out = trpdata_.start_out_ + next_out_; // this is the coarse bin
  const VMStubTE& outervmstub = outervmstubs_[outmem_]->getVMStubTEBinned(ibin_out, istub_out_);
//   if (outervmstub.stub()->layerdisk() >= N_LAYER)
//     std::cout << "BENDBITS seed " << iSeed_ << " PS " << outervmstub.stub()->isPSmodule()
//             << " nbits " << outervmstub.bend().nbits() << std::endl;

  int rzbin_out = (outervmstub.vmbits().value() & (settings_->NLONGVMBINS() - 1));
  if (trpdata_.start_out_ != ibin_out)  // if looking at the "next" bin
    rzbin_out += (1 << NFINERZBITS);

  bool rz_out_ok = !(rzbin_out < trpdata_.rzbinfirst_out_ ||
                     rzbin_out - trpdata_.rzbinfirst_out_ > trpdata_.rzdiffmax_out_);

  // phi / bend cuts on outer
  FPGAWord ifinephiouter = outervmstub.finephi();
  assert(ifinephiouter == outervmstub.finephi()); // not sure why it is needed
  // retrieve lut value: first calculate the phi value, as done in TrackletLUT
  const int nfinephi_out = settings_->nfinephi(1, iSeed_);
  const int shiftout = nbitsfinephi_ - settings_->nbitsallstubs(layerdisk2_) - settings_->nbitsvmte(1, iSeed_) - nfinephi_out;
  int outerfinephi = ((((int)outervmstubs_[outmem_]->phibin() - 1) << nfinephi_out) + (int)ifinephiouter.value()) << shiftout;

//   int outerfinephi = iAllStub_ * (1 << (nbitsfinephi_ - settings_->nbitsallstubs(outervmstub.stub()->layerdisk()))) +
//                      phi_out_ * (1 << settings_->nfinephi(1, iSeed_)) + ifinephiouter.value();
//   if (phi_out_ >= 2 * settings_->nvmte(1, iSeed_))                     
//       outerfinephi = iAllStub_ * (1 << (nbitsfinephi_ - settings_->nbitsallstubs(outervmstub.stub()->layerdisk()))) +
//                      (phi_out_ - 24) * (1 << settings_->nfinephi(1, iSeed_)) + ifinephiouter.value(); // 24 = 3 * settings_.nvmte(1, iSeed) 

//   debugging issue with phi fine bins
  const FPGAWord& pc = outervmstub.stub()->phicorr();
  int truefine = pc.bits(pc.nbits() - nbitsfinephi_, nbitsfinephi_);  // same definition as middlefinephi
  if (truefine != outerfinephi) std::cout << "FINEPHI_MISMATCH seed " << iSeed_ << " " << truefine << " " << outerfinephi << std::endl;
                     
  int idphi_out = outerfinephi - trpdata_.middlefinephi_;
  bool inrange_out = true;
  if (iSeed_ == 8 || iSeed_ == 9 || iSeed_==10) {
    inrange_out = (idphi_out < (1 << (nbitsfinephiouterdiff_ - 1))) && (idphi_out >= -(1 << (nbitsfinephiouterdiff_ - 1)));
  }  
  int idphi_out_for_index = idphi_out & ((1 << nbitsfinephiouterdiff_) - 1);

  bool pass_pt_cut_out = true;
  FPGAWord outerbend = outervmstub.bend();
  if (iSeed_ == 8 || iSeed_ == 9 || iSeed_==10) {
    int ptouterindex = projPtIndex(idphi_out_for_index, layerdisk2_, outervmstub, ibin_out, rzbin_out);
//     int ptouterindex = (idphi_out_for_index << outerbend.nbits()) + outerbend.value();
    int ptmiddleindex = (idphi_out_for_index << trpdata_.middlebend_.nbits()) + trpdata_.middlebend_.value();
    pass_pt_cut_out = pttablemiddle_->lookup(ptmiddleindex) && pttableouter_->lookup(ptouterindex);
  }

  if (!(rz_out_ok && inrange_out && pass_pt_cut_out)) {
    if (settings_->debugTracklet()) {
      edm::LogVerbatim("Tracklet") << "Outer stub rejected";
    }
    n_rej_outer_++;
    advanceOuterStub();   
    return;  
  }


  // inner phi window + allowed inner bends from (idphi_out, middle bend, outer bend)
  int dphi_in_lo = -(1 << (nbitsfinephiinnerdiff_ - 1));
  int dphi_in_hi = (1 << (nbitsfinephiinnerdiff_ - 1)) - 1;
  int innerbendmask = -1;  // all inner bends allowed
  if (iSeed_ == 8 || iSeed_ == 9) {
    int phibend_index = (idphi_out_for_index << (trpdata_.middlebend_.nbits() + outerbend.nbits())) +
                        (trpdata_.middlebend_.value() << outerbend.nbits()) + 
                        outerbend.value();
    int window = pairphiwindow_->lookup(phibend_index);
    if (window < 0) {           // no track compatible with dphi_out and the two bends at all
      advanceOuterStub();
      n_rej_outer_pair_bend_++;
      return;
    }
    int half = 1 << (nbitsfinephiinnerdiff_ - 1);
    dphi_in_lo = ((window >> nbitsfinephiinnerdiff_) & ((1 << nbitsfinephiinnerdiff_) - 1)) - half;
    dphi_in_hi = (window & ((1 << nbitsfinephiinnerdiff_) - 1)) - half;
    innerbendmask = window >> (2 * nbitsfinephiinnerdiff_);
  }

  // inner rz range from pair, which depends on ibin_out
  int rel_pos = rzbin_out - trpdata_.rzbinfirst_out_;   
  int rzstart_in_pair =  trpdata_.rzstart_in_pair_.at(rel_pos); 
  int rzlast_in_pair = rzstart_in_pair + trpdata_.rznext_in_pair_.at(rel_pos);
  // fine window in absolute fine-bin units (coarse << NFINERZBITS) + fine -> used per inner stub
  int rzfinelo_in_pair = (rzstart_in_pair << NFINERZBITS) + trpdata_.rzbinfirst_in_pair_.at(rel_pos);
  int rzfinehi_in_pair = rzfinelo_in_pair + trpdata_.rzdiffmax_in_pair_.at(rel_pos);

  if (!innerEntryCompatible(nproj_in_, rzstart_in_pair, rzlast_in_pair, dphi_in_lo, dphi_in_hi)) {
    advanceInnerBin();
    n_rej_in_mem_pair_++;
    return;
  }

  // retrieve inner stub
  n_triplets_tested_++;
  int ibin_in = trpdata_.start_in_ + next_in_;
  const VMStubTE& innervmstub = innervmstubs_[inmem_]->getVMStubTEBinned(ibin_in, istub_in_);
//   if (innervmstub.stub()->layerdisk() >= N_LAYER)
//     std::cout << "INNER BENDBITS seed " << iSeed_ << " PS " << innervmstub.stub()->isPSmodule()
//             << " nbits " << innervmstub.bend().nbits() << std::endl;

  // info for phi / bend cuts on inner
  FPGAWord ifinephiinner = innervmstub.finephi();
  assert(ifinephiinner == innervmstub.finephi());
//   int innerfinephi = iAllStub_ * (1 << (nbitsfinephi_ - settings_->nbitsallstubs(innervmstub.stub()->layerdisk()))) +
//                      phi_in_ * (1 << settings_->nfinephi(1, iSeed_)) + ifinephiinner.value();
//   if (phi_in_ >= 2 * settings_->nvmte(1, iSeed_))                     
//       innerfinephi = iAllStub_ * (1 << (nbitsfinephi_ - settings_->nbitsallstubs(innervmstub.stub()->layerdisk()))) +
//                      (phi_in_ - 24) * (1 << settings_->nfinephi(1, iSeed_)) + ifinephiinner.value(); // 24 = 3 * settings_.nvmte(1, iSeed) 

  const unsigned int row = innervmrow_[inmem_];   
  const int nfinephi_in = settings_->nfinephi(row, iSeed_);
  const int shiftin = nbitsfinephi_ - settings_->nbitsallstubs(layerdisk3_) - settings_->nbitsvmte(row, iSeed_) - nfinephi_in;
  int innerfinephi = ((((int)innervmstubs_[inmem_]->phibin() - 1) << nfinephi_in) + (int)ifinephiinner.value()) << shiftin;

  int idphi_in = innerfinephi - trpdata_.middlefinephi_;
  bool inrange_in = true;
  if (iSeed_ == 8 || iSeed_ == 9 || iSeed_==10) {
    inrange_in = (idphi_in < (1 << (nbitsfinephiinnerdiff_ - 1))) && (idphi_in >= -(1 << (nbitsfinephiinnerdiff_ - 1)));
  }  
  int idphi_in_for_index = idphi_in & ((1 << nbitsfinephiinnerdiff_) - 1);

  // check if r/z of inner stubs is within projection range
  int rzbin_in = (innervmstub.vmbits().value() & (settings_->NLONGVMBINS() - 1));
  if ((trpdata_.start_in_ != ibin_in))
    rzbin_in += (1 << NFINERZBITS);

  bool rz_in_ok = !(rzbin_in < trpdata_.rzbinfirst_in_ ||
                    rzbin_in - trpdata_.rzbinfirst_in_ > trpdata_.rzdiffmax_in_);

  // phi / bend cuts on inner
  bool pass_pt_cut_inner = true;
  bool in_pair_window = true;  
  FPGAWord innerbend = innervmstub.bend();
  if (iSeed_ == 8 || iSeed_ == 9 || iSeed_==10) {
//     int ptinnerindex = (idphi_in_for_index << innerbend.nbits()) + innerbend.value();
//     int ptmiddleinindex = (idphi_in_for_index << trpdata_.middlebend_.nbits()) + trpdata_.middlebend_.value();
    int ptinnerindex = projPtIndex(idphi_in_for_index, layerdisk3_, innervmstub, ibin_in, rzbin_in);
    int ptmiddleinindex = idphi_in_for_index;
    if (layerdisk3_ >= N_LAYER) {
      const int ir_in = ((ibin_in & 3) << 1) + ((rzbin_in & ((1 << NFINERZBITS) - 1)) >> (NFINERZBITS - 1));
      ptmiddleinindex = (ptmiddleinindex << 3) + ir_in;
    }
    ptmiddleinindex = (ptmiddleinindex << trpdata_.middlebend_.nbits()) + trpdata_.middlebend_.value();

    pass_pt_cut_inner = pttablemiddlein_->lookup(ptmiddleinindex) && pttableinner_->lookup(ptinnerindex);
    in_pair_window = (idphi_in >= dphi_in_lo && idphi_in <= dphi_in_hi) &&
                     ((innerbendmask >> innerbend.value()) & 1);
  }

  // fine r/z window of the inner stub from the (middle, outer) pair. Depends on the outer stub,
  // so a failure here must NOT mark the inner stub as bad.
  int rzfine_in_abs = (trpdata_.start_in_ << NFINERZBITS) + rzbin_in;  // rzbin_in already includes +8 for the next bin
  bool in_pair_rz = (rzfine_in_abs >= rzfinelo_in_pair && rzfine_in_abs <= rzfinehi_in_pair);

  if (!(rz_in_ok && inrange_in && pass_pt_cut_inner)) {
    if (settings_->debugTracklet()) {
      edm::LogVerbatim("Tracklet") << "Inner stub rejected";
    }
    trpdata_.bad_inner_stub_[badInnerIndex()] = true;
    n_rej_inner_++;
  } else if (!in_pair_rz) {  // inner stub outside the r/z window from the pair
//     int miss = (rzfine_in_abs < rzfinelo_in_pair) ? rzfine_in_abs - rzfinelo_in_pair : rzfine_in_abs - rzfinehi_in_pair;
//     std::cout << "PAIRRZMISS," << iSeed_ << "," << miss << std::endl;
    if (settings_->debugTracklet()) {
      edm::LogVerbatim("Tracklet") << "Inner stub rejected because not passing r/z cut from pair";
    }
    n_rej_pair_++;
  } else if (!in_pair_window){  // inner stub not passing phi cut from pair
    if (settings_->debugTracklet()) {
      edm::LogVerbatim("Tracklet") << "Inner stub rejected because not passing phi cut from pair";
    }
    n_rej_inner_++;
  } else {  // condition on inner stub satisfied

    candtriplet_ =
        std::tuple<const Stub*, const Stub*, const Stub*>(innervmstub.stub(), trpdata_.stub_, outervmstub.stub());
    goodtriplet_ = true;

    int rzbinfirst_out_new = -1; // tmp
    int rzdiffmax_out_new = -1; // tmp
    L1StubTriplet myTriplet = makeL1StubTriplet(
      innervmstub.stub(), trpdata_.stub_, outervmstub.stub(), 
      iSector, iTC, count_trpunits,
      trpdata_.rzbinfirst_out_, trpdata_.rzbinfirst_in_, rzbinfirst_out_new,
      trpdata_.rzdiffmax_out_, trpdata_.rzdiffmax_in_, rzdiffmax_out_new,
      rzbin_out, rzbin_in, ibin_out, ibin_in, 
      innervmstub.vmbits().value() & (settings_->NLONGVMBINS() - 1),
      outervmstub.vmbits().value() & (settings_->NLONGVMBINS() - 1)
      );
    
    foundtriplets.push_back(myTriplet);

  }

  // go to next projection (looping through all inner stubs for each outer stub)
  advanceIndices();
}


void TripletEngineUnit::advanceIndices() {
  istub_in_++;
  if (istub_in_ >= nstub_in_) {  // if gone through all in stubs, move to next in proj bin
    nproj_in_++;
    istub_in_ = 0;
    if (nproj_in_ >= trpdata_.projbin_in_.size()) {  // if gone through all in proj bins, move to next out stub
      istub_out_++;
      nproj_in_ = 0;
      if (istub_out_ >= nstub_out_) {  // if gone through all out stubs, move to next out proj bin
        nproj_out_++;
        istub_out_ = 0;
        if (nproj_out_ >= trpdata_.projbin_out_.size()) {  // if gone through all out proj bins, reset everything and stop engine unit
          istub_in_ = 0;
          istub_out_ = 0;
          nproj_in_ = 0;
          nproj_out_ = 0;
//           if (iSeed_ == 8) std::cout << "METRIC_TEU_EXACT_TRIPLETS: " << n_triplets_tested_ << std::endl;
          idle_ = true;
          return;
        }
        // get next out proj bin
        std::tie(next_out_, outmem_, nstub_out_, phi_out_) = trpdata_.projbin_out_[nproj_out_];
      }
    }
    // get next in proj bin
    std::tie(next_in_, inmem_, nstub_in_, phi_in_) = trpdata_.projbin_in_[nproj_in_];
  }
}

void TripletEngineUnit::advanceInnerBin() {

  nproj_in_++;
  istub_in_ = 0;
  if (nproj_in_ >= trpdata_.projbin_in_.size()) {  // if gone through all in proj bins, move to next out stub
    istub_out_++;
    nproj_in_ = 0;
    if (istub_out_ >= nstub_out_) {  // if gone through all out stubs, move to next out proj bin
      nproj_out_++;
      istub_out_ = 0;
      if (nproj_out_ >= trpdata_.projbin_out_.size()) {  // if gone through all out proj bins, reset everything and stop engine unit
        istub_in_ = 0;
        istub_out_ = 0;
        nproj_in_ = 0;
        nproj_out_ = 0;
//         if (iSeed_ == 8) std::cout << "METRIC_TEU_EXACT_TRIPLETS: " << n_triplets_tested_ << std::endl;
        idle_ = true;
        return;
      }
      // get next out proj bin
      std::tie(next_out_, outmem_, nstub_out_, phi_out_) = trpdata_.projbin_out_[nproj_out_];
    }
  }
  // get next in proj bin
  std::tie(next_in_, inmem_, nstub_in_, phi_in_) = trpdata_.projbin_in_[nproj_in_];
}

void TripletEngineUnit::advanceOuterStub() {
  istub_in_ = 0;
  nproj_in_ = 0;
  istub_out_++;
  if (istub_out_ >= nstub_out_) {
    istub_out_ = 0;
    nproj_out_++;
    if (nproj_out_ >= trpdata_.projbin_out_.size()) {
      nproj_out_ = 0;
      idle_ = true;
      return;
    }
    std::tie(next_out_, outmem_, nstub_out_, phi_out_) = trpdata_.projbin_out_[nproj_out_];
  }
  std::tie(next_in_, inmem_, nstub_in_, phi_in_) = trpdata_.projbin_in_[0];
}


// index of the current inner stub in bad_inner_stub_
size_t TripletEngineUnit::badInnerIndex() const {
  return (inmem_ * trpdata_.max_nbins_ + trpdata_.start_in_ + next_in_) * trpdata_.max_nstubs_ + istub_in_;
}

// from the current inner position, move forward (within this outer stub's inner loop) to the first
// inner stub NOT marked bad. Returns false if there is none left.
// could hardware do a find-first-set-bit over the bad-stub mask, one step?
bool TripletEngineUnit::nextGoodInner() {
  while (nproj_in_ < trpdata_.projbin_in_.size()) {
    std::tie(next_in_, inmem_, nstub_in_, phi_in_) = trpdata_.projbin_in_[nproj_in_];
    while (istub_in_ < nstub_in_) {
      if (!trpdata_.bad_inner_stub_[badInnerIndex()])
        return true;
      istub_in_++;
    }
    nproj_in_++;
    istub_in_ = 0;
  }
  return false;
}

bool TripletEngineUnit::innerEntryCompatible(
    unsigned int k, int rzstart_in_pair, int rzlast_in_pair, int dphi_lo, int dphi_hi) const {
  int next, mem, nstubs, reg;
  std::tie(next, mem, nstubs, reg) = trpdata_.projbin_in_[k];

  // rz check: coarse bin of this entry must lie inside the pair window [rzstart_in_pair, rzlast_in_pair]
  int ibin_in = trpdata_.start_in_ + next;
  if (ibin_in < rzstart_in_pair || ibin_in > rzlast_in_pair)
//   if (ibin_in < rzstart_in_pair)
    return false;

  // phi: idphi range covered by this memory, compared with the pair window.
  // phibin() is the 1-based VM bin counted over the whole sector (e.g. L2L3D1 D1: x1..x4, y5..y8, z9..z12, w13..w16),
  // so own and neighbouring allstub regions are handled without region letters or hardcoded offsets.
  // Units: middle fine phi (nbitsfinephi_ bits per sector).
  const int shift = innervmshift_[mem];
  int lo = ((static_cast<int>(innervmstubs_[mem]->phibin()) - 1) << shift) - trpdata_.middlefinephi_;
  int hi = lo + (1 << shift) - 1;
  return hi >= dphi_lo && lo <= dphi_hi;
}
