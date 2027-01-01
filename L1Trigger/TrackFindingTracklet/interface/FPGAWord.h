#ifndef L1Trigger_TrackFindingTracklet_interface_FPGAWord_h
#define L1Trigger_TrackFindingTracklet_interface_FPGAWord_h

#include <string>
#include <cassert>

// Represents individual field (e.g. phi or r) of digitized stub data.

namespace trklet {

  class FPGAWord {
  public:
    // Max. number of bits an FPGAWord may hold. (Where does this come from?)
    static constexpr int kMaxNbits = 21;

    FPGAWord();

    FPGAWord(int value, int nbits, bool positive = true, int line = -1, const char* file = nullptr);

    ~FPGAWord() = default;

    void set(int value, int nbits, bool positive = true, int line = -1, const char* file = nullptr);

    // Return binary representation
    std::string str() const;

    // Return numbit bits starting with the lsb.
    unsigned int bits(unsigned int lsb, unsigned int numbit) const;

    int value() const { return value_; }
    int nbits() const { return nbits_; }

    bool atExtreme() const;

    bool operator==(const FPGAWord& other) const;

  private:
    // Error handling
    [[noreturn]] static void throwError(const char* what, int value, int nbits, int line, const char* file);

    int value_{-1};
    int nbits_{-1};
    bool positive_{true};
  };
};  // namespace trklet
#endif
