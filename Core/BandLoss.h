// ArborVerb - Core/BandLoss.h
//
// The objective the mesh is fitted against: a multi-band log-energy-envelope
// distance between the model impulse response and a target impulse response.
//
// This is deliberately NOT a sample-wise waveform match. Two rooms that sound
// identical have completely different sample values; what they share is how
// energy is distributed over time and frequency. So the loss compares, per
// octave band and per short frame, the log energy of model and target - which
// captures the decay curve, the early-reflection build-up and the colouration
// all at once.
//
// evaluate() also returns dJ/dy for every output sample, which is what gets
// time-reversed and injected back into the mesh.
#pragma once
#include <vector>
#include <complex>

namespace arbor {

class BandLoss {
public:
    // numSamples is the length of the impulse responses being compared.
    void prepare (double sampleRate, int numSamples);

    // Analyse the target once. Length is truncated / zero-padded to numSamples.
    void setTarget (const std::vector<float>& targetIR);

    // Returns the scalar loss and fills dJdy (size numSamples).
    float evaluate (const std::vector<float>& modelIR, std::vector<float>& dJdy);

    int   numBands()   const { return (int) bandSpec.size(); }
    int   numSamples() const { return N; }
    // Per-band target reverberation time, from a least-squares fit to the
    // band's log energy decay. Used to seed the closed-form attenuator design.
    float targetT60 (int band) const;
    float targetT60Low()  const;
    float targetT60High() const;

private:
    using cx = std::complex<float>;

    void designBands();
    void fft (std::vector<cx>& a, bool inverse) const;
    void bandFilter (const std::vector<cx>& spectrumIn, int band, std::vector<float>& out) const;

    double fs = 48000.0;
    int N = 0, L = 513, nfft = 0;
    int win = 1024, hop = 256, frames = 0;

    std::vector<std::pair<float,float>> bandSpec;   // (lo, hi) in Hz
    std::vector<std::vector<cx>> H;                 // band filter spectra
    std::vector<float> window;                      // analysis window
    std::vector<std::vector<float>> targetLogE;     // [band][frame]
    std::vector<std::vector<float>> targetE;
    std::vector<std::vector<float>> frameWeight;    // [band][frame]
    std::vector<float> t60;                         // [band]

    // scratch, reused across calls
    mutable std::vector<cx> spec, scratch, accum;
    mutable std::vector<float> bandSig, dBand;
};

} // namespace arbor
