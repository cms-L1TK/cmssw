#ifndef L1Trigger_TrackFindingTracklet_KalmanFilterFormats_h
#define L1Trigger_TrackFindingTracklet_KalmanFilterFormats_h

/*----------------------------------------------------------------------
Classes to calculate and provide dataformats used by Kalman Filter emulator
enabling tuning of bit widths
----------------------------------------------------------------------*/

#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "L1Trigger/TrackFindingTracklet/interface/DataFormats.h"

#include <vector>
#include <cmath>
#include <initializer_list>
#include <tuple>
#include <utility>
#include <array>
#include <string>

namespace trklet {

  /*
  *          All variable names & equations come from Fruhwirth KF paper
  *          http://dx.doi.org/10.1016/0168-9002%2887%2990887-4
  *          Summary of variables:
  *          m = hit position (phi,z)
  *          V = hit position 2x2 covariance matrix in (phi,z).
  *          x = helix params
  *          C = helix params 4x4 covariance matrix
  *          r = residuals
  *          H = 2x4 derivative matrix (expected stub position w.r.t. helix params)
  *          K = KF gain 2x2 matrix
  *          x' & C': Updated values of x & C after KF iteration
  *          Boring: F = unit matrix; pxcov = C
  *          Summary of equations:
  *          S = H*C (2x4 matrix); St = Transpose S
  *          R = V + H*C*Ht (KF paper) = V + H*St (used here at simpler): 2x2 matrix
  *          Rinv = Inverse R
  *          K = St * Rinv : 2x2 Kalman gain matrix * det(R)
  *          r = m - H*x
  *          x' = x + K*r
  *          C' = C - K*H*C (KF paper) = C - K*S (used here as simpler)
  */
  enum class VariableKF {
    begin,
    x0 = begin,
    x1,
    x2,
    x3,
    x4,
    H,
    m0,
    m1,
    d0,
    d1,
    v0,
    v1,
    r0,
    r1,
    S00,
    S01,
    S12,
    S13,
    S04,
    S00Shifted,
    S01Shifted,
    S12Shifted,
    S13Shifted,
    S04Shifted,
    K00,
    K10,
    K21,
    K31,
    K40,
    R00,
    R11,
    R00Rough,
    R11Rough,
    invR00Approx,
    invR11Approx,
    invR00Cor,
    invR11Cor,
    invR00,
    invR11,
    C00,
    C01,
    C11,
    C22,
    C23,
    C33,
    C44,
    C40,
    C41,
    dH,
    invdH,
    invdH2,
    H2,
    Hm0,
    Hm1,
    Hv0,
    Hv1,
    H2v0,
    H2v1,
    invH,
    dHdH,
    invdHdH,
    w,
    Wr,
    Wrr,
    dr,
    invdr,
    x1i,
    x4i,
    x0Sq,
    x1Sq,
    x4Sq,
    x0x1,
    x4x0,
    x4x1,
    invW,
    Zn2,
    x3Num,
    HSum,
    drRough,
    invDrApprox,
    invDrCor,
    Zn2Shifted,
    WShifted,
    WrShifted,
    WrrShifted,
    end
  };
  inline constexpr int operator+(VariableKF v) { return static_cast<int>(v); }
  inline constexpr VariableKF operator+(VariableKF v, int i) { return VariableKF(+v + i); }

  // Configuration
  struct ConfigKF {
    bool enableIntegerEmulation_;
    double d0PriorVariance_;
    int widthR00_;
    int widthR11_;
    int widthX0_;
    int widthX1_;
    int widthX2_;
    int widthX3_;
    int widthC00_;
    int widthC01_;
    int widthC11_;
    int widthC22_;
    int widthC23_;
    int widthC33_;
    int widthC44_;
    int widthC40_;
    int widthC41_;
    int widthDr_;
    int baseShiftx0_;
    int baseShiftx1_;
    int baseShiftx2_;
    int baseShiftx3_;
    int baseShiftx4_;
    int baseShiftr0_;
    int baseShiftr1_;
    int baseShiftS00_;
    int baseShiftS01_;
    int baseShiftS12_;
    int baseShiftS13_;
    int baseShiftS04_;
    int baseShiftR00_;
    int baseShiftR11_;
    int baseShiftInvR00Approx_;
    int baseShiftInvR11Approx_;
    int baseShiftInvR00Cor_;
    int baseShiftInvR11Cor_;
    int baseShiftInvR00_;
    int baseShiftInvR11_;
    int baseShiftS00Shifted_;
    int baseShiftS01Shifted_;
    int baseShiftS12Shifted_;
    int baseShiftS13Shifted_;
    int baseShiftS04Shifted_;
    int baseShiftK00_;
    int baseShiftK10_;
    int baseShiftK21_;
    int baseShiftK31_;
    int baseShiftK40_;
    int baseShiftC00_;
    int baseShiftC01_;
    int baseShiftC11_;
    int baseShiftC22_;
    int baseShiftC23_;
    int baseShiftC33_;
    int baseShiftC44_;
    int baseShiftC40_;
    int baseShiftC41_;
    int baseShiftInvDH_;
    int baseShiftInvDH2_;
    int baseShiftHv0_;
    int baseShiftHv1_;
    int baseShiftH2v0_;
    int baseShiftH2v1_;
    int baseShiftInvH_;
    int baseShiftDHDH_;
    int baseShiftInvDHDH_;
    int baseShiftW_;
    int baseShiftWr_;
    int baseShiftWrr_;
    int baseShiftDr_;
    int baseShiftInvDr_;
    int baseShiftX1i_;
    int baseShiftX4i_;
    int baseShiftInvW_;
    int baseShiftZn2_;
    int baseShiftX3Num_;
    int baseShiftInvDrApprox_;
    int baseShiftInvDrCor_;
    int baseShiftZn2Shifted_;
    int baseShiftWShifted_;
    int baseShiftWrShifted_;
    int baseShiftWrrShifted_;
    int baseShiftX0Sq_;
    int baseShiftX1Sq_;
    int baseShiftX4Sq_;
    int baseShiftX0X1_;
    int baseShiftX4X0_;
    int baseShiftX4X1_;
  };

  class DataFormatKF {
  public:
    DataFormatKF(const VariableKF& v, bool twos, bool enableIntegerEmulation, int width, double base, double range);
    ~DataFormatKF() = default;
    double digi(double val) const { return enableIntegerEmulation_ ? (tt::floor(val / base_) + .5) * base_ : val; }
    bool twos() const { return twos_; }
    int width() const { return width_; }
    double base() const { return base_; }
    double range() const { return range_; }
    double min() const { return min_; }
    double abs() const { return abs_; }
    double max() const { return max_; }
    // returns false if data format would oferflow for this double value
    bool inRange(double d) const;
    void updateRangeActual(double d);
    int integer(double d) const { return tt::floor(d / base_); }

  protected:
    VariableKF v_;
    bool twos_;
    bool enableIntegerEmulation_;
    int width_;
    double base_;
    double range_;
    double min_;
    double abs_;
    double max_;
  };

  class KalmanFilterFormats {
  public:
    KalmanFilterFormats();
    ~KalmanFilterFormats() = default;
    DataFormatKF& format(VariableKF v) { return formats_[+v]; }
    const Setup* setup() const { return dataFormats_->setup(); }
    const DataFormats* dataFormats() const { return dataFormats_; }
    void consume(const DataFormats* dataFormats, const ConfigKF& iConfig);
    void endJob(std::stringstream& ss);
    double d0PriorVariance() const { return iConfig_.d0PriorVariance_; }

  private:
    template <VariableKF it = VariableKF::begin>
    void fillFormats();
    ConfigKF iConfig_;
    const DataFormats* dataFormats_;
    std::vector<DataFormatKF> formats_;
  };

  // function template for DataFormat generation
  template <VariableKF v>
  DataFormatKF makeDataFormat(const DataFormats* dataFormats, const ConfigKF& iConfig);

  template <>
  DataFormatKF makeDataFormat<VariableKF::x0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::x1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::x2>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::x3>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::x4>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::H>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::m0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::m1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::d0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::d1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::v0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::v1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::r0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::r1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S00>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S01>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S12>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S13>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S04>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S00Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S01Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S12Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S13Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::S04Shifted>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::K00>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::K10>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::K21>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::K31>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::K40>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::R00>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::R11>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::R00Rough>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::R11Rough>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00Approx>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11Approx>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00Cor>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11Cor>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR00>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invR11>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C00>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C01>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C11>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C22>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C23>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C33>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C44>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C40>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::C41>(const DataFormats* dataFormats, const ConfigKF& iConfig);

  template <>
  DataFormatKF makeDataFormat<VariableKF::dH>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invdH>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invdH2>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::H2>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::Hm0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::Hm1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::Hv0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::Hv1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::H2v0>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::H2v1>(const DataFormats* dataFormats, const ConfigKF& iConfig);
  template <>
  DataFormatKF makeDataFormat<VariableKF::invH>(const DataFormats* dataFormats, const ConfigKF& iConfig);

}  // namespace trklet

#endif
