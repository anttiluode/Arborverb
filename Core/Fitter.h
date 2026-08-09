// ArborVerb - Core/Fitter.h
//
// Two-stage fit, and the split is deliberate:
//
//   Stage 1 (closed form). Reverberation time per band has an exact answer -
//   Jot's attenuator design - so it is solved, not searched. This costs one
//   analysis pass and gets the decay approximately right immediately.
//
//   Stage 2 (adjoint). Everything the closed form cannot express - the early
//   reflection pattern, the modal colouration, the way energy moves between
//   bands - is fitted by gradient descent using the exact gradient obtained
//   from one backward pass through the same mesh.
//
// Only stage 2 needs the machinery. Do not credit the adjoint with the decay.
#pragma once
#include "Mesh.h"
#include "BandLoss.h"
#include <functional>
#include <atomic>

namespace arbor {

struct FitOptions {
    int   iterations   = 120;
    float learningRate = 0.02f;
    float edgeGainMin  = 0.20f;
    int   maxFitSamples = 24000;    // 0.5 s: the adjoint's job is the early field,
                                    // the closed-form decay already owns the tail
    bool  fitEdgeGains = true;
    bool  fitTaps      = true;
};

struct FitReport {
    float initialLoss = 0.0f;
    float finalLoss   = 0.0f;
    int   iterations  = 0;
    float t60Low = 0.0f, t60High = 0.0f;
    bool  cancelled = false;
};

class Fitter {
public:
    // progress(iteration, loss) is called once per iteration; return false to stop.
    using Progress = std::function<bool (int, float)>;

    FitReport fit (Mesh& mesh,
                   const std::vector<float>& targetIR,
                   double sampleRate,
                   const FitOptions& opt,
                   Progress progress = {});

    // Stage 1 alone - useful for a fast preview before committing to a fit.
    void seedFromTarget (Mesh& mesh,
                         const std::vector<float>& targetIR,
                         double sampleRate,
                         float& t60LowOut, float& t60HighOut);

private:
    BandLoss loss;
};

} // namespace arbor
