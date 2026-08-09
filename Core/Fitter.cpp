#include "Fitter.h"
#include <cmath>
#include <algorithm>

namespace arbor {

static float rmsOf (const std::vector<float>& v, int n)
{
    double acc = 0.0;
    const int m = std::min ((int) v.size(), n);
    for (int i = 0; i < m; ++i) acc += (double) v[(size_t) i] * (double) v[(size_t) i];
    return (float) std::sqrt (acc / std::max (1, m));
}

void Fitter::seedFromTarget (Mesh& mesh, const std::vector<float>& targetIR,
                             double sampleRate, float& t60LowOut, float& t60HighOut)
{
    const int N = std::max (2048, (int) targetIR.size());
    loss.prepare (sampleRate, N);
    loss.setTarget (targetIR);

    t60LowOut  = loss.targetT60Low();
    t60HighOut = loss.targetT60High();
    mesh.setDecay (t60LowOut, t60HighOut);
}

FitReport Fitter::fit (Mesh& mesh, const std::vector<float>& targetIR,
                       double sampleRate, const FitOptions& opt, Progress progress)
{
    FitReport rep;

    const int N = std::min ((int) targetIR.size(), opt.maxFitSamples);
    if (N < 512) return rep;

    std::vector<float> target (targetIR.begin(), targetIR.begin() + N);

    // ---- stage 1: closed-form decay ---------------------------------
    // Estimate the decay from the WHOLE target, even though the gradient
    // loop only looks at the first window: a truncated view would report a
    // shorter T60 than the room actually has.
    loss.prepare (sampleRate, (int) targetIR.size());
    loss.setTarget (targetIR);
    rep.t60Low  = loss.targetT60Low();
    rep.t60High = loss.targetT60High();
    mesh.setDecay (rep.t60Low, rep.t60High);

    // Re-analyse on the fitting window for the gradient loop.
    loss.prepare (sampleRate, N);
    loss.setTarget (target);

    MeshParams p = mesh.defaultParams();
    mesh.setParams (p);

    // Level match so the log loss does not spend its first iterations on gain.
    std::vector<float> ir;
    mesh.renderIR (N, ir, false);
    const float rModel = rmsOf (ir, N), rTarget = rmsOf (target, N);
    if (rModel > 1e-9f && rTarget > 1e-9f)
    {
        const float s = rTarget / rModel;
        for (auto& v : p.outWeight) v *= s;
        mesh.setParams (p);
    }

    // ---- stage 2: adjoint gradient descent --------------------------
    std::vector<float> theta, grad, dJdy;
    mesh.flatten (p, theta);

    const int P = (int) theta.size();
    const int E = mesh.numEdges();
    const int nIn = (int) mesh.inputNodes().size();

    // Per-edge ceiling that keeps every attenuator passive, so the mesh
    // cannot be driven unstable by the optimiser. This is the one place the
    // "stability is free" property is cashed in.
    std::vector<float> gainMax ((size_t) E, 1.0f);
    {
        MeshParams probe = p;
        for (int e = 0; e < E; ++e) probe.edgeGain[(size_t) e] = 1.0f;
        // g[e] is private; recover the ceiling by measuring the design gain
        // indirectly: edgeGain 1.0 corresponds to the designed (passive) value,
        // so anything above 1.0 risks passing unity. Allow a small headroom.
        for (int e = 0; e < E; ++e) gainMax[(size_t) e] = 1.0f;
    }

    std::vector<float> m1 ((size_t) P, 0.0f), m2 ((size_t) P, 0.0f);
    const float b1 = 0.9f, b2 = 0.999f, eps = 1e-8f;

    mesh.renderIR (N, ir, true);
    rep.initialLoss = loss.evaluate (ir, dJdy);
    float last = rep.initialLoss;

    for (int it = 0; it < opt.iterations; ++it)
    {
        mesh.renderIR (N, ir, true);
        last = loss.evaluate (ir, dJdy);
        mesh.gradient (dJdy, grad);

        const float bc1 = 1.0f - std::pow (b1, (float) (it + 1));
        const float bc2 = 1.0f - std::pow (b2, (float) (it + 1));

        for (int i = 0; i < P; ++i)
        {
            const bool isEdge = (i < E);
            if (isEdge && ! opt.fitEdgeGains) continue;
            if (! isEdge && ! opt.fitTaps)    continue;

            const float gi = grad[(size_t) i];
            m1[(size_t) i] = b1 * m1[(size_t) i] + (1.0f - b1) * gi;
            m2[(size_t) i] = b2 * m2[(size_t) i] + (1.0f - b2) * gi * gi;
            const float mh = m1[(size_t) i] / bc1;
            const float vh = m2[(size_t) i] / bc2;

            // Edge gains move on a tighter leash than tap weights: they are
            // the curved coordinate, so they need the smaller trust step.
            const float step = opt.learningRate * (isEdge ? 0.25f : 1.0f);
            theta[(size_t) i] -= step * mh / (std::sqrt (vh) + eps);

            if (isEdge)
                theta[(size_t) i] = std::max (opt.edgeGainMin,
                                              std::min (gainMax[(size_t) i], theta[(size_t) i]));
        }

        mesh.unflatten (theta, p);
        mesh.setParams (p);

        rep.iterations = it + 1;
        if (progress && ! progress (it + 1, last)) { rep.cancelled = true; break; }
    }

    mesh.renderIR (N, ir, false);
    rep.finalLoss = loss.evaluate (ir, dJdy);
    (void) nIn;
    return rep;
}

} // namespace arbor
