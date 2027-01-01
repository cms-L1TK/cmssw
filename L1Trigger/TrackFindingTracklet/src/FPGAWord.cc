#include "L1Trigger/TrackFindingTracklet/interface/FPGAWord.h"

#include "FWCore/Utilities/interface/Exception.h"

using namespace std;
using namespace trklet;

FPGAWord::FPGAWord() {}

FPGAWord::FPGAWord(int value, int nbits, bool positive, int line, const char* file) {
  set(value, nbits, positive, line, file);
}

void FPGAWord::set(int value, int nbits, bool positive, int line, const char* file) {
  if (positive && value < 0)
    throwError("negative value for unsigned word", value, nbits, line, file);
  if (nbits > kMaxNbits)
    throwError("too many bits", value, nbits, line, file);
  if (nbits <= 0)
    throwError("too few bits", value, nbits, line, file);
  if (positive) {
    if (value >= (1 << nbits))
      throwError("value too large", value, nbits, line, file);
  } else {
    if (value >= (1 << (nbits - 1)))
      throwError("value too large", value, nbits, line, file);
    if (value < -(1 << (nbits - 1)))
      throwError("value too negative", value, nbits, line, file);
  }
  value_ = value;
  nbits_ = nbits;
  positive_ = positive;
}

std::string FPGAWord::str() const {
  if (nbits_ == -1)
    throw cms::Exception("LogicError") << "Accessing str of non-initialized FPGA word";

  int valtmp = value_;
  // Fill from the least significant bit, which is the last character.
  string str(nbits_, '0');
  for (int i = nbits_ - 1; i >= 0; i--) {
    if (valtmp & 1)
      str[i] = '1';
    valtmp >>= 1;
  }

  return str;
}

unsigned int FPGAWord::bits(unsigned int lsb, unsigned int numbit) const {
  assert(lsb + numbit <= (unsigned int)nbits());
  return (value_ >> lsb) & ((1 << numbit) - 1);
}

bool FPGAWord::atExtreme() const {
  if (positive_) {
    return (value_ == 0) || (value_ == (1 << nbits_) - 1);
  }
  return ((value_ == (-(1 << (nbits_ - 1)))) || (value_ == ((1 << (nbits_ - 1)) - 1)));
}

bool FPGAWord::operator==(const FPGAWord& other) const {
  return (value_ == other.value_) && (nbits_ == other.nbits_) && (positive_ == other.positive_);
}

void FPGAWord::throwError(const char* what, int value, int nbits, int line, const char* file) {
  throw cms::Exception("LogicError") << "FPGAWord: " << what << " (value = " << value << ", nbits = " << nbits
                                     << ") at " << (file != nullptr ? file : "unknown file") << ":" << line;
}
