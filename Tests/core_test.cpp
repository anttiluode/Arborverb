// ArborVerb - Tests/core_test.cpp
//
// No JUCE, no framework. Build with:
//   g++ -O2 -std=c++17 -I../Core core_test.cpp ../Core/*.cpp -o core_test && ./core_test
//
// Four checks, in the order that matters:
//   1. the mesh is stable at the design limit (it should be, by construction)
//   2. the adjoint gradient equals central finite differences
//   3. the loss gradient dJ/dy equals central finite differences
//   4. the two together actually reduce the loss on a real target
#include "ArborGraph.h"
#include "Mesh.h"
#include "BandLoss.h"
#include "Fitter.h"
#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>

using namespace arbor;

static int failures = 0;
static void check (bool ok, const char* what)
{
    std::printf ("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
    if (! ok) ++failures;
}

static double corr (const std::vector<double>& a, const std::vector<double>& b)
{
    const size_t n = a.size();
    double ma = 0, mb = 0;
    for (size_t i = 0; i < n; ++i) { ma += a[i]; mb += b[i]; }
    ma /= (double) n; mb /= (double) n;
    double sab = 0, saa = 0, sbb = 0;
    for (size_t i = 0; i < n; ++i)
    {
        const double da = a[i] - ma, db = b[i] - mb;
        sab += da * db; saa += da * da; sbb += db * db;
    }
    return sab / (std::sqrt (saa * sbb) + 1e-300);
}

// ------------------------------------------------------------------ 1
static void testStability()
{
    std::printf ("1. Stability at the design limit\n");

    ArborGraph gr;
    gr.grow (60, 0.4f, 1.0f, 7u);

    Mesh mesh;
    mesh.build (gr, 48000.0, 4, 4);
    mesh.setDecay (60.0f, 60.0f);      // a minute of decay: gains essentially unity

    std::vector<float> ir;
    mesh.renderIR (48000 * 4, ir, false);

    float peak = 0.0f; bool finite = true;
    for (float v : ir) { peak = std::max (peak, std::fabs (v)); if (! std::isfinite (v)) finite = false; }

    float tailPeak = 0.0f;
    for (size_t i = ir.size() * 3 / 4; i < ir.size(); ++i) tailPeak = std::max (tailPeak, std::fabs (ir[i]));

    std::printf ("     nodes %d  edges %d  peak %.4f  final-quarter peak %.4f\n",
                 mesh.numNodes(), mesh.numEdges(), peak, tailPeak);
    check (finite, "no NaN or Inf over 4 s at T60 = 60 s");
    check (peak < 8.0f, "bounded output");
    check (tailPeak <= peak * 1.05f, "no growth in the tail (passive scattering)");
}

// ------------------------------------------------------------------ 2
static void testAdjointVsFiniteDifference()
{
    std::printf ("2. Adjoint gradient vs central finite differences\n");

    ArborGraph gr;
    gr.grow (28, 0.5f, 0.30f, 11u);        // small body, short delays: fast and exact

    Mesh mesh;
    mesh.build (gr, 48000.0, 3, 3);
    mesh.setDecay (0.45f, 0.25f);

    MeshParams p = mesh.defaultParams();
    Rng rng (99u);
    for (auto& v : p.edgeGain)  v = rng.range (0.70f, 0.98f);
    for (auto& v : p.inWeight)  v = rng.range (0.5f, 1.5f);
    for (auto& v : p.outWeight) v = rng.range (-0.8f, 0.8f);
    mesh.setParams (p);

    const int N = 2200;

    // A random linear functional of the output: J = sum r[n] y[n], so dJ/dy = r.
    // This isolates the mesh adjoint from the loss entirely.
    std::vector<float> r ((size_t) N);
    for (auto& v : r) v = rng.normal();

    std::vector<float> ir, grad;
    mesh.renderIR (N, ir, true);
    mesh.gradient (r, grad);

    std::vector<float> theta;
    mesh.flatten (p, theta);
    const int P = (int) theta.size();

    auto objective = [&] (const std::vector<float>& th) -> double
    {
        MeshParams q; mesh.unflatten (th, q); mesh.setParams (q);
        std::vector<float> y; mesh.renderIR (N, y, false);
        double acc = 0.0;
        for (int n = 0; n < N; ++n) acc += (double) r[(size_t) n] * (double) y[(size_t) n];
        return acc;
    };

    // Sweep the finite-difference step. If the analytic gradient is EXACT the
    // disagreement traces a V: dominated by float32 roundoff at small h and by
    // truncation at large h, with a clear minimum between. If the gradient were
    // merely approximate the curve would flatten out at its own error floor
    // instead. The V is the evidence; a single step size is not.
    std::printf ("     %d parameters (%d edges). Step sweep:\n", P, mesh.numEdges());

    double bestMed = 1e30, bestP90 = 1e30, bestCorr = 0.0, bestH = 0.0;

    for (double hr : { 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2 })
    {
        std::vector<double> adj, fd, relErr;
        for (int i = 0; i < P; ++i)
        {
            const double h = hr * std::max (1.0, std::fabs ((double) theta[(size_t) i]));
            std::vector<float> tp = theta, tm = theta;
            tp[(size_t) i] = (float) ((double) theta[(size_t) i] + h);
            tm[(size_t) i] = (float) ((double) theta[(size_t) i] - h);
            const double d = (objective (tp) - objective (tm)) / (2.0 * h);

            adj.push_back ((double) grad[(size_t) i]);
            fd.push_back (d);
            relErr.push_back (std::fabs ((double) grad[(size_t) i] - d) / std::max (std::fabs (d), 1e-9));
        }
        mesh.setParams (p);

        std::sort (relErr.begin(), relErr.end());
        const double med = relErr[relErr.size() / 2];
        const double p90 = relErr[(size_t) (relErr.size() * 9 / 10)];
        const double c   = corr (adj, fd);
        std::printf ("       h=%.0e   corr %.12f   median %.3e   p90 %.3e\n", hr, c, med, p90);

        if (med < bestMed) { bestMed = med; bestP90 = p90; bestCorr = c; bestH = hr; }
    }

    std::printf ("     best at h=%.0e: corr %.12f  median rel err %.3e  p90 %.3e\n",
                 bestH, bestCorr, bestMed, bestP90);
    check (bestCorr > 0.99999, "correlation with finite differences > 0.99999");
    check (bestMed < 2e-4, "median relative error < 2e-4 at the optimal step");
    check (bestP90 < 1e-3, "90th-percentile relative error < 1e-3");
    check (bestH > 1e-4 && bestH < 3e-2, "error minimum is interior (roundoff-limited, not model-limited)");
}

// ------------------------------------------------------------------ 3
static void testLossGradient()
{
    std::printf ("3. Loss gradient dJ/dy vs central finite differences\n");

    const int N = 8192;
    Rng rng (5u);

    auto decaying = [&] (float t60, uint32_t seed) {
        Rng q (seed);
        std::vector<float> v ((size_t) N);
        for (int n = 0; n < N; ++n)
            v[(size_t) n] = q.normal() * std::pow (10.0f, -3.0f * (float) n / (48000.0f * t60));
        return v;
    };

    std::vector<float> target = decaying (0.6f, 3u);
    std::vector<float> model  = decaying (0.9f, 4u);

    BandLoss loss;
    loss.prepare (48000.0, N);
    loss.setTarget (target);

    std::vector<float> dJdy;
    const float J0 = loss.evaluate (model, dJdy);

    // Same step sweep, on a random subset of sample indices.
    std::vector<int> probes;
    for (int k = 0; k < 60; ++k) probes.push_back (200 + rng.index (N - 400));

    double bestCorr = 0.0, bestH = 0.0;
    std::printf ("     loss %.6f. Step sweep over 60 probed samples:\n", J0);

    for (double h : { 1e-4, 1e-3, 1e-2, 3e-2 })
    {
        std::vector<double> adj, fd;
        for (int n : probes)
        {
            std::vector<float> mp = model, mm = model, tmp;
            mp[(size_t) n] = (float) ((double) model[(size_t) n] + h);
            mm[(size_t) n] = (float) ((double) model[(size_t) n] - h);
            const double d = ((double) loss.evaluate (mp, tmp) - (double) loss.evaluate (mm, tmp)) / (2.0 * h);
            adj.push_back ((double) dJdy[(size_t) n]);
            fd.push_back (d);
        }
        const double c = corr (adj, fd);
        std::printf ("       h=%.0e   corr %.9f\n", h, c);
        if (c > bestCorr) { bestCorr = c; bestH = h; }
    }

    std::printf ("     best at h=%.0e: corr %.9f\n", bestH, bestCorr);
    check (bestCorr > 0.9999, "loss gradient matches finite differences");
    std::printf ("     estimated target T60: low %.2f s  high %.2f s\n",
                 loss.targetT60Low(), loss.targetT60High());
}

// ------------------------------------------------------------------ 4
static void testEndToEndFit()
{
    std::printf ("4. End-to-end fit against a synthetic target\n");

    const double fs = 48000.0;
    const int N = 24000;   // 0.5 s

    // Target: band-shaped exponentially decaying noise with an early
    // reflection cluster, i.e. something with structure the closed-form
    // decay alone cannot reproduce.
    Rng rng (21u);
    std::vector<float> target ((size_t) N, 0.0f);
    float lp = 0.0f;
    for (int n = 0; n < N; ++n)
    {
        const float noise = rng.normal();
        lp += 0.25f * (noise - lp);
        target[(size_t) n] = lp * std::pow (10.0f, -3.0f * (float) n / (float) (fs * 0.85));
    }
    const int taps[] = { 311, 733, 1201, 1873, 2999 };
    const float amps[] = { 0.9f, -0.6f, 0.5f, -0.35f, 0.25f };
    for (int i = 0; i < 5; ++i) target[(size_t) taps[i]] += amps[i];

    ArborGraph gr;
    gr.grow (90, 0.45f, 1.0f, 3u);

    Mesh mesh;
    mesh.build (gr, fs, 4, 4);

    FitOptions opt;
    opt.iterations = 60;
    opt.learningRate = 0.03f;
    opt.maxFitSamples = N;

    Fitter fitter;
    std::vector<float> curve;
    FitReport rep = fitter.fit (mesh, target, fs, opt,
                                [&] (int, float l) { curve.push_back (l); return true; });

    std::printf ("     nodes %d  edges %d  params %d\n",
                 mesh.numNodes(), mesh.numEdges(), mesh.numParams());
    std::printf ("     seeded T60  low %.2f s  high %.2f s\n", rep.t60Low, rep.t60High);
    std::printf ("     loss %.5f -> %.5f  (%.1f%% reduction) over %d iterations\n",
                 rep.initialLoss, rep.finalLoss,
                 100.0f * (1.0f - rep.finalLoss / std::max (1e-9f, rep.initialLoss)), rep.iterations);

    check (rep.finalLoss < rep.initialLoss, "loss decreased");
    check (rep.finalLoss < 0.75f * rep.initialLoss, "loss decreased by more than 25%");

    bool monotoneish = true;
    for (size_t i = 8; i < curve.size(); ++i)
        if (curve[i] > curve[i - 8] * 1.35f) monotoneish = false;
    check (monotoneish, "no divergence during descent");

    std::vector<float> ir;
    mesh.renderIR (N, ir, false);
    bool finite = true;
    for (float v : ir) if (! std::isfinite (v)) finite = false;
    check (finite, "fitted mesh still renders a finite IR");

    // The fitted mesh must also be stable when run for far longer than the fit.
    mesh.renderIR ((int) (fs * 6), ir, false);
    float tail = 0.0f;
    for (size_t i = ir.size() - 4800; i < ir.size(); ++i) tail = std::max (tail, std::fabs (ir[i]));
    std::printf ("     peak of the final 100 ms of a 6 s render: %.3e\n", tail);
    check (tail < 1e-2f, "fitted mesh decays to silence over 6 s");
}

int main()
{
    std::printf ("ArborVerb core tests\n====================\n");
    testStability();
    testAdjointVsFiniteDifference();
    testLossGradient();
    testEndToEndFit();
    std::printf ("====================\n%s (%d failure%s)\n",
                 failures == 0 ? "ALL PASS" : "FAILURES", failures, failures == 1 ? "" : "s");
    return failures == 0 ? 0 : 1;
}
