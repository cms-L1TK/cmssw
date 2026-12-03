#include "L1Trigger/TrackFindingTracklet/interface/KalmanFilterFormats.h"

#include <vector>
#include <deque>
#include <cmath>
#include <tuple>
#include <iterator>
#include <algorithm>
#include <limits>
#include <cstring>

namespace trklet {

  // NOTE: this order must exactly match the VariableKF enum in KalmanFilterFormats.h.
  // fillFormats<>() walks the enum from begin to end and appends to formats_ in that order, and endJob() / updateRangeActual() index into this list positionally.
  constexpr auto variableKFstrs_ = {
      "x0",        "x1",         "x2",         "x3",         "x4",         "H",          "m0",           "m1",           "d0",
      "d1",        "v0",         "v1",         "r0",         "r1",         "S00",          "S01",          "S12",
      "S13",       "S04",        "S00Shifted", "S01Shifted", "S12Shifted", "S13Shifted", "S04Shifted",     "K00",          "K10",          "K21",
      "K31",       "K40",        "R00",        "R11",        "R00Rough",   "R11Rough",   "invR00Approx", "invR11Approx", "invR00Cor",
      "invR11Cor", "invR00",     "invR11",     "C00",        "C01",        "C11",          "C22",          "C23",
      "C33",       "C44",          "C40",      "C41",        "dH",         "invdH",      "invdH2",     "H2",         "Hm0",          "Hm1",          "Hv0",
      "Hv1",       "H2v0",       "H2v1",       "invH",         "dHdH",       "invdHdH",      "w",
      "Wr",           "Wrr",          "dr",         "invdr",        "x1i",
      "x4i",          "x0Sq",       "x1Sq",         "x4Sq",         "x0x1",
      "x4x0",         "x4x1",       "invW",         "Zn2",          "x3Num",
      "HSum",       "drRough",      "invDrApprox",  "invDrCor",     "Zn2Shifted",
      "WShifted",   "WrShifted",    "WrrShifted"};

  // Forward declarations so makeDataFormat<> specialisations can reference each other regardless of definition order below... can't remember which ones casued issues 
  // (an explicit specialisation must be declared before any use that would otherwise implicitly instantiate the primary template).
  template <> DataFormatKF makeDataFormat<VariableKF::x4>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::S04>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::S04Shifted>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::K40>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::C44>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::C40>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::C41>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invH>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::dHdH>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invdHdH>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::w>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::Wr>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::Wrr>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::dr>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invdr>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x1i>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x4i>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x0Sq>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x1Sq>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x4Sq>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x0x1>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x4x0>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x4x1>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invW>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::Zn2>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::x3Num>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::HSum>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::drRough>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invDrApprox>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::invDrCor>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::Zn2Shifted>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::WShifted>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::WrShifted>(const DataFormats*, const ConfigKF&);
  template <> DataFormatKF makeDataFormat<VariableKF::WrrShifted>(const DataFormats*, const ConfigKF&);

  void KalmanFilterFormats::endJob(std::stringstream& ss) {
    const int wName =
        std::strlen(*std::max_element(variableKFstrs_.begin(), variableKFstrs_.end(), [](const auto& a, const auto& b) {
          return std::strlen(a) < std::strlen(b);
        }));
    for (VariableKF v = VariableKF::begin; v != VariableKF::end; v = VariableKF(+v + 1)) {
      const double r =
          format(v).twos() ? std::max(std::abs(format(v).min()), std::abs(format(v).max())) * 2. : format(v).max();
      const int delta = format(v).width() - std::ceil(std::log2(r / format(v).base()));
      ss << std::setw(wName) << *std::next(variableKFstrs_.begin(), +v) << ": ";
      ss << std::setw(3) << (delta == -2147483648 ? "-" : std::to_string(delta)) << std::endl;
    }
  }

  KalmanFilterFormats::KalmanFilterFormats() { formats_.reserve(+VariableKF::end); }

  void KalmanFilterFormats::consume(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    iConfig_ = iConfig;
    dataFormats_ = dataFormats;
    fillFormats();
  }

  template <VariableKF it>
  void KalmanFilterFormats::fillFormats() {
    formats_.emplace_back(makeDataFormat<it>(dataFormats_, iConfig_));
    if constexpr (it + 1 != VariableKF::end)
      fillFormats<it + 1>();
  }

  DataFormatKF::DataFormatKF(
      const VariableKF& v, bool twos, bool enableIntegerEmulation, int width, double base, double range)
      : v_(v),
        twos_(twos),
        enableIntegerEmulation_(enableIntegerEmulation),
        width_(width),
        base_(base),
        range_(range),
        min_(std::numeric_limits<double>::max()),
        abs_(std::numeric_limits<double>::max()),
        max_(std::numeric_limits<double>::lowest()) {}

  // returns false if data format would overflow for this double value
  bool DataFormatKF::inRange(double d) const {
    if (twos_)
      return d >= -range_ / 2. && d < range_ / 2.;
    return d >= 0 && d < range_;
  }

  void DataFormatKF::updateRangeActual(double d) {
    min_ = std::min(min_, d);
    abs_ = std::min(abs_, std::abs(d));
    max_ = std::max(max_, d);
    if (enableIntegerEmulation_ && !inRange(d)) {
      std::string v = *std::next(variableKFstrs_.begin(), +v_);
      cms::Exception exception("out_of_range");
      exception.addContext("trackFindingTracklet:DataFormatKF::updateRangeActual");
      exception << "Variable " << v << " = " << d << " is out of range " << (twos_ ? -range_ / 2. : 0) << " to "
                << (twos_ ? range_ / 2. : range_) << "." << std::endl;
      if (twos_ || d >= 0.)
        exception.addAdditionalInfo("Consider raising BaseShift" + v + " in KalmanFilterFormats_cfi.py.");
      exception.addAdditionalInfo("Consider disabling integer emulation in KalmanFilterFormats_cfi.py.");
      throw exception;
    }
  }

  // ---------------------------------------------------------------------------------
  // helix parameters
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::x0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& input = dataFormats->format(Variable::inv2R, Process::kf);
    const int width = iConfig.widthX0_;
    const double range = 2. * input.range();
    const int baseShift = input.width() - width + 1;
    const double base = std::pow(2, baseShift) * input.base();
    return DataFormatKF(VariableKF::x0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& input = dataFormats->format(Variable::phi0, Process::kf);
    const int width = iConfig.widthX1_;
    const double range = 2. * input.range();
    const int baseShift = input.width() - width + 1;
    const double base = std::pow(2, baseShift) * input.base();
    return DataFormatKF(VariableKF::x1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x2>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& input = dataFormats->format(Variable::cot, Process::kf);
    const int width = iConfig.widthX2_;
    const double range = 2. * input.range();
    const int baseShift = input.width() - width + 1;
    const double base = std::pow(2, baseShift) * input.base();
    return DataFormatKF(VariableKF::x2, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x3>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& input = dataFormats->format(Variable::z0, Process::kf);
    const int width = iConfig.widthX3_;
    const double range = 2. * input.range();
    const int baseShift = input.width() - width + 1;
    const double base = std::pow(2, baseShift) * input.base();
    return DataFormatKF(VariableKF::x3, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // d0 has no format of its own in DataFormats, so Variable::z0 (cm) is used as the length-scale proxy for x4 and the d0 covariances. 
  template <>
  DataFormatKF makeDataFormat<VariableKF::x4>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& input = dataFormats->format(Variable::z0, Process::kf);  // TODO: Switch to Variable::d0 when it exists.
    const int baseShift = iConfig.baseShiftx4_;
    const double base = std::pow(2, baseShift) * input.base();
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x4, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // stub inputs
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::H>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dr = dataFormats->format(Variable::r, Process::dr);
    const double base = dr.base();
    const int width = dr.width();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::H, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::m0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dr = dataFormats->format(Variable::phi, Process::dr);
    const double base = dr.base();
    const int width = dr.width();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::m0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::m1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dr = dataFormats->format(Variable::z, Process::dr);
    const double base = dr.base();
    const int width = dr.width();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::m1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::d0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dr = dataFormats->format(Variable::dPhi, Process::dr);
    const double base = dr.base();
    const int width = dr.width();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::d0, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::d1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dr = dataFormats->format(Variable::dZ, Process::dr);
    const double base = dr.base();
    const int width = dr.width();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::d1, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::v0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dPhi = dataFormats->format(Variable::dPhi, Process::dr);
    const DataFormatKF S01 = makeDataFormat<VariableKF::S01>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthDSPbu();
    const double rangeMin = dPhi.range() * dPhi.range() / 3.;
    const double baseShifted = S01.base();
    const int baseShift = tt::ilog2(rangeMin / baseShifted) - width;
    const double base = baseShifted * std::pow(2., baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::v0, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::v1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& dZ = dataFormats->format(Variable::dZ, Process::dr);
    const DataFormatKF S13 = makeDataFormat<VariableKF::S13>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthDSPbu();
    const double rangeMin = dZ.range() * dZ.range() / 3.;
    const double baseShifted = S13.base();
    const int baseShift = tt::ilog2(rangeMin / baseShifted) - width;
    const double base = baseShifted * std::pow(2., baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::v1, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // residuals
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::r0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int width = dataFormats->setup()->widthDSPbb();
    const int baseShift = iConfig.baseShiftr0_;
    const double base = std::pow(2., baseShift) * x1.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::r0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::r1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftr1_;
    const double base = std::pow(2., baseShift) * x3.base();
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::r1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // S = H*C
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::S00>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x0 = dataFormats->format(Variable::inv2R, Process::kf);
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftS00_;
    const double base = std::pow(2., baseShift) * x0.base() * x1.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S00, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S01>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftS01_;
    const double base = std::pow(2., baseShift) * x1.base() * x1.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S01, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S12>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x2 = dataFormats->format(Variable::cot, Process::kf);
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftS12_;
    const double base = std::pow(2., baseShift) * x2.base() * x3.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S12, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S13>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftS13_;
    const double base = std::pow(2., baseShift) * x3.base() * x3.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S13, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S04>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x4 = dataFormats->format(Variable::z0, Process::kf);  // d0 proxy
    const int baseShift = iConfig.baseShiftS04_;
    const double base = std::pow(2., baseShift) * x4.base() * x4.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S04, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S00Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x0 = dataFormats->format(Variable::inv2R, Process::kf);
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftS00Shifted_;
    const double base = std::pow(2., baseShift) * x0.base() * x1.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S00Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S01Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftS01Shifted_;
    const double base = std::pow(2., baseShift) * x1.base() * x1.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S01Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S12Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x2 = dataFormats->format(Variable::cot, Process::kf);
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftS12Shifted_;
    const double base = std::pow(2., baseShift) * x2.base() * x3.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S12Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S13Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftS13Shifted_;
    const double base = std::pow(2., baseShift) * x3.base() * x3.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S13Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::S04Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x4 = dataFormats->format(Variable::z0, Process::kf);  // d0 proxy
    const int baseShift = iConfig.baseShiftS04Shifted_;
    const double base = std::pow(2., baseShift) * x4.base() * x4.base();
    const int width = dataFormats->setup()->widthDSPab();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::S04Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // Kalman gain
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::K00>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x0 = dataFormats->format(Variable::inv2R, Process::kf);
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftK00_;
    const double base = std::pow(2., baseShift) * x0.base() / x1.base();
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::K00, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::K10>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftK10_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::K10, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::K21>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x2 = dataFormats->format(Variable::cot, Process::kf);
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftK21_;
    const double base = std::pow(2., baseShift) * x2.base() / x3.base();
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::K21, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::K31>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftK31_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::K31, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::K40>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftK40_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPbb();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::K40, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // R and its dynamic cancelling stuff
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::R00>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftR00_;
    const int width = iConfig.widthR00_;
    const double base = std::pow(2., baseShift) * x1.base() * x1.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::R00, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::R11>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftR11_;
    const int width = iConfig.widthR11_;
    const double base = std::pow(2., baseShift) * x3.base() * x3.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::R11, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::R00Rough>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF R00 = makeDataFormat<VariableKF::R00>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthAddrBRAM18();
    const double range = R00.range();
    const int baseShift = R00.width() - width;
    const double base = std::pow(2., baseShift) * R00.base();
    return DataFormatKF(VariableKF::R00Rough, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::R11Rough>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF R11 = makeDataFormat<VariableKF::R11>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthAddrBRAM18();
    const double range = R11.range();
    const int baseShift = R11.width() - width;
    const double base = std::pow(2., baseShift) * R11.base();
    return DataFormatKF(VariableKF::R11Rough, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00Approx>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftInvR00Approx_;
    const double base = std::pow(2., baseShift) / x1.base() / x1.base();
    const int width = dataFormats->setup()->widthDSPbu();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invR00Approx, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11Approx>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftInvR11Approx_;
    const double base = std::pow(2., baseShift) / x3.base() / x3.base();
    const int width = dataFormats->setup()->widthDSPbu();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invR11Approx, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00Cor>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftInvR00Cor_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPau();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invR00Cor, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11Cor>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftInvR11Cor_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPau();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invR11Cor, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftInvR00_;
    const double base = std::pow(2., baseShift) / x1.base() / x1.base();
    const int width = dataFormats->setup()->widthDSPbu();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invR00, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftInvR11_;
    const double base = pow(2., baseShift) / x3.base() / x3.base();
    const int width = dataFormats->setup()->widthDSPbu();
    const double range = base * pow(2, width);
    return DataFormatKF(VariableKF::invR11, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // Covariance matrix
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::C00>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x0 = dataFormats->format(Variable::inv2R, Process::kf);
    const int baseShift = iConfig.baseShiftC00_;
    const int width = iConfig.widthC00_;
    const double base = std::pow(2., baseShift) * x0.base() * x0.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C00, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C01>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x0 = dataFormats->format(Variable::inv2R, Process::kf);
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftC01_;
    const int width = iConfig.widthC01_;
    const double base = std::pow(2., baseShift) * x0.base() * x1.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C01, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C11>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x1 = dataFormats->format(Variable::phi0, Process::kf);
    const int baseShift = iConfig.baseShiftC11_;
    const int width = iConfig.widthC11_;
    const double base = std::pow(2., baseShift) * x1.base() * x1.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C11, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C22>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x2 = dataFormats->format(Variable::cot, Process::kf);
    const int baseShift = iConfig.baseShiftC22_;
    const int width = iConfig.widthC22_;
    const double base = std::pow(2., baseShift) * x2.base() * x2.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C22, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C23>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x2 = dataFormats->format(Variable::cot, Process::kf);
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftC23_;
    const int width = iConfig.widthC23_;
    const double base = std::pow(2., baseShift) * x2.base() * x3.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C23, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C33>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x3 = dataFormats->format(Variable::z0, Process::kf);
    const int baseShift = iConfig.baseShiftC33_;
    const int width = iConfig.widthC33_;
    const double base = std::pow(2., baseShift) * x3.base() * x3.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C33, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C44>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x4 = dataFormats->format(Variable::z0, Process::kf);  // d0 proxy
    const int baseShift = iConfig.baseShiftC44_;
    const int width = iConfig.widthC44_;
    const double base = std::pow(2., baseShift) * x4.base() * x4.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C44, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C40>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x4 = dataFormats->format(Variable::z0, Process::kf);  // d0 proxy
    const int baseShift = iConfig.baseShiftC40_;
    const int width = iConfig.widthC40_;
    const double base = std::pow(2., baseShift) * x4.base() * x4.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C40, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::C41>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormat& x4 = dataFormats->format(Variable::z0, Process::kf);  // d0 proxy
    const int baseShift = iConfig.baseShiftC41_;
    const int width = iConfig.widthC41_;
    const double base = std::pow(2., baseShift) * x4.base() * x4.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::C41, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // 2-stub seed
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::dH>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthAddrBRAM18();
    const double base = H.base() * std::pow(2, H.width() - width);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::dH, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invdH>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvDH_;
    const int width = dataFormats->setup()->widthDSPbu();
    const double base = std::pow(2., baseShift) / H.base();
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::invdH, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invdH2>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvDH2_;
    const int width = dataFormats->setup()->widthDSPbu();
    const double base = std::pow(2., baseShift) / (H.base() * H.base());
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::invdH2, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::H2>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int width = H.width() + H.width();
    const double base = H.base() * H.base();
    const double range = H.range() * H.range();
    return DataFormatKF(VariableKF::H2, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Hm0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF m0 = makeDataFormat<VariableKF::m0>(dataFormats, iConfig);
    const int width = H.width() + m0.width();
    const double base = H.base() * m0.base();
    const double range = H.range() * m0.range();
    return DataFormatKF(VariableKF::Hm0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Hm1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF m1 = makeDataFormat<VariableKF::m1>(dataFormats, iConfig);
    const int width = H.width() + m1.width();
    const double base = H.base() * m1.base();
    const double range = H.range() * m1.range();
    return DataFormatKF(VariableKF::Hm1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Hv0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF v0 = makeDataFormat<VariableKF::v0>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthDSPab();
    const int baseShift = iConfig.baseShiftHv0_;
    const double base = H.base() * v0.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::Hv0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Hv1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF v1 = makeDataFormat<VariableKF::v1>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthDSPab();
    const int baseShift = iConfig.baseShiftHv1_;
    const double base = H.base() * v1.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::Hv1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::H2v0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF v0 = makeDataFormat<VariableKF::v0>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftH2v0_;
    const int width = dataFormats->setup()->widthDSPau();
    const double base = H.base() * H.base() * v0.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::H2v0, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::H2v1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const DataFormatKF v1 = makeDataFormat<VariableKF::v1>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthDSPau();
    const int baseShift = iConfig.baseShiftH2v1_;
    const double base = H.base() * H.base() * v1.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2., width);
    return DataFormatKF(VariableKF::H2v1, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // ---------------------------------------------------------------------------------
  // 5-parameter fit and 3-stub seed
  // ---------------------------------------------------------------------------------

  template <>
  DataFormatKF makeDataFormat<VariableKF::invH>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvH_;
    const int width = dataFormats->setup()->widthDSPbu();
    const double base = std::pow(2., baseShift) / H.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invH, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::dHdH>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF dH = makeDataFormat<VariableKF::dH>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftDHDH_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * dH.base() * dH.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::dHdH, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invdHdH>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF dHdH = makeDataFormat<VariableKF::dHdH>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvDHDH_;
    const int width = dataFormats->setup()->widthDSPbb();
    const double base = std::pow(2., baseShift) / dHdH.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invdHdH, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::w>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF v1 = makeDataFormat<VariableKF::v1>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftW_;
    const int width = dataFormats->setup()->widthDSPbu();
    const double base = std::pow(2., baseShift) / v1.range();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::w, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Wr>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF w = makeDataFormat<VariableKF::w>(dataFormats, iConfig);
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftWr_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * w.base() * H.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::Wr, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::Wrr>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wr = makeDataFormat<VariableKF::Wr>(dataFormats, iConfig);
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftWrr_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * Wr.base() * H.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::Wrr, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // dr = W*Wrr - Wr*Wr: difference of products, so (like R00/R11/C00) a tunable width
  template <>
  DataFormatKF makeDataFormat<VariableKF::dr>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wr = makeDataFormat<VariableKF::Wr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftDr_;
    const int width = iConfig.widthDr_;
    const double base = std::pow(2., baseShift) * Wr.base() * Wr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::dr, false, iConfig.enableIntegerEmulation_, width, base, range);  // unsigned: floored at 0
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invdr>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF dr = makeDataFormat<VariableKF::dr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvDr_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) / dr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invdr, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x1i>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x0 = makeDataFormat<VariableKF::x0>(dataFormats, iConfig);
    const DataFormatKF HSum = makeDataFormat<VariableKF::HSum>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX1i_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * x0.base() * HSum.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x1i, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x4i>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x0 = makeDataFormat<VariableKF::x0>(dataFormats, iConfig);
    const DataFormatKF H2 = makeDataFormat<VariableKF::H2>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX4i_;
    const int width = dataFormats->setup()->widthDSPab();  // single multiply -> DSP-pinned
    const double base = std::pow(2., baseShift) * x0.base() * H2.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x4i, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // Squares / cross products feeding C00, C11, C44, C01, C40, C41 of the seed.
  // Single multiplies -> DSP-pinned width, each with its own tunable baseShift.
  template <>
  DataFormatKF makeDataFormat<VariableKF::x0Sq>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x0 = makeDataFormat<VariableKF::x0>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX0Sq_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x0.base() * x0.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x0Sq, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x1Sq>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x1i = makeDataFormat<VariableKF::x1i>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX1Sq_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x1i.base() * x1i.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x1Sq, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x4Sq>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x4i = makeDataFormat<VariableKF::x4i>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX4Sq_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x4i.base() * x4i.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x4Sq, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x0x1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x0 = makeDataFormat<VariableKF::x0>(dataFormats, iConfig);
    const DataFormatKF x1i = makeDataFormat<VariableKF::x1i>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX0X1_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x0.base() * x1i.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x0x1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x4x0>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x4i = makeDataFormat<VariableKF::x4i>(dataFormats, iConfig);
    const DataFormatKF x0 = makeDataFormat<VariableKF::x0>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX4X0_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x4i.base() * x0.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x4x0, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::x4x1>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF x4i = makeDataFormat<VariableKF::x4i>(dataFormats, iConfig);
    const DataFormatKF x1i = makeDataFormat<VariableKF::x1i>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX4X1_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = x4i.base() * x1i.base() * std::pow(2, baseShift);
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x4x1, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invW>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF w = makeDataFormat<VariableKF::w>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvW_;
    const int width = dataFormats->setup()->widthDSPbu();
    const double base = std::pow(2., baseShift) / w.range();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invW, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // Zn2 = W*Wrz - Wr*Wz: difference of products, tunable width
  template <>
  DataFormatKF makeDataFormat<VariableKF::Zn2>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF w = makeDataFormat<VariableKF::w>(dataFormats, iConfig);
    const DataFormatKF Wrr = makeDataFormat<VariableKF::Wrr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftZn2_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * w.base() * Wrr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::Zn2, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // x3Num = Wz - x2*Wr
  template <>
  DataFormatKF makeDataFormat<VariableKF::x3Num>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wr = makeDataFormat<VariableKF::Wr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftX3Num_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * Wr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::x3Num, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // H + H for x1_i = -x0_i * (H_j + H_k)
  template <>
  DataFormatKF makeDataFormat<VariableKF::HSum>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF H = makeDataFormat<VariableKF::H>(dataFormats, iConfig);
    const int width = H.width() + 1;  // +1 bit for addition growth
    const double base = H.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::HSum, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // BRAM lookup + Newton-Raphson reciprocal of dr (same structure as R00Rough / invR00Approx / invR00Cor). 
  // Only valid for dr bounded away from zero: unlike R00/R11, dr has no v0/v1-style physical floor, so a minimum-dr cut upstream is required.
  template <>
  DataFormatKF makeDataFormat<VariableKF::drRough>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF dr = makeDataFormat<VariableKF::dr>(dataFormats, iConfig);
    const int width = dataFormats->setup()->widthAddrBRAM18();
    const double range = dr.range();
    const int baseShift = dr.width() - width - 1;
    const double base = std::pow(2., baseShift) * dr.base();
    return DataFormatKF(VariableKF::drRough, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invDrApprox>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wr = makeDataFormat<VariableKF::Wr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftInvDrApprox_;
    const double base = std::pow(2., baseShift) / Wr.base() / Wr.base();  // ~1/dr units
    const int width = dataFormats->setup()->widthDSPbu();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invDrApprox, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::invDrCor>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const int baseShift = iConfig.baseShiftInvDrCor_;
    const double base = std::pow(2., baseShift);
    const int width = dataFormats->setup()->widthDSPau();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::invDrCor, false, iConfig.enableIntegerEmulation_, width, base, range);
  }

  // Numerators pre-multiplied by the same dynamic 2^shiftDr as dr, so that X_shifted * invDr = X / dr (same trick as S00Shifted etc. undoing shiftR00).
  template <>
  DataFormatKF makeDataFormat<VariableKF::Zn2Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Zn2 = makeDataFormat<VariableKF::Zn2>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftZn2Shifted_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * Zn2.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::Zn2Shifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::WShifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF w = makeDataFormat<VariableKF::w>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftWShifted_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * w.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::WShifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::WrShifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wr = makeDataFormat<VariableKF::Wr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftWrShifted_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * Wr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::WrShifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

  template <>
  DataFormatKF makeDataFormat<VariableKF::WrrShifted>(const DataFormats* dataFormats, const ConfigKF& iConfig) {
    const DataFormatKF Wrr = makeDataFormat<VariableKF::Wrr>(dataFormats, iConfig);
    const int baseShift = iConfig.baseShiftWrrShifted_;
    const int width = dataFormats->setup()->widthDSPab();
    const double base = std::pow(2., baseShift) * Wrr.base();
    const double range = base * std::pow(2, width);
    return DataFormatKF(VariableKF::WrrShifted, true, iConfig.enableIntegerEmulation_, width, base, range);
  }

}  // namespace trklet