#include "BandLoss.h"
#include <cmath>
#include <algorithm>

namespace arbor {

static const float kEps = 1e-12f;

void BandLoss::fft (std::vector<cx>& a, bool inverse) const
{
    const int n = (int) a.size();
    for (int i = 1, j = 0; i < n; ++i)
    {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap (a[(size_t) i], a[(size_t) j]);
    }
    for (int len = 2; len <= n; len <<= 1)
    {
        const float ang = (inverse ? 2.0f : -2.0f) * 3.14159265358979f / (float) len;
        const cx wl (std::cos (ang), std::sin (ang));
        for (int i = 0; i < n; i += len)
        {
            cx w (1.0f, 0.0f);
            for (int k = 0; k < len / 2; ++k)
            {
                const cx u = a[(size_t) (i + k)];
                const cx v = a[(size_t) (i + k + len / 2)] * w;
                a[(size_t) (i + k)] = u + v;
                a[(size_t) (i + k + len / 2)] = u - v;
                w *= wl;
            }
        }
    }
    if (inverse)
    {
        const float s = 1.0f / (float) n;
        for (auto& x : a) x *= s;
    }
}

void BandLoss::designBands()
{
    const float ny = (float) (fs * 0.5);
    const float edges[] = { 0.0f, 180.0f, 400.0f, 900.0f, 2000.0f, 4500.0f, ny };

    bandSpec.clear();
    for (int i = 0; i + 1 < (int) (sizeof (edges) / sizeof (edges[0])); ++i)
        if (edges[i + 1] <= ny + 1.0f)
            bandSpec.push_back ({ edges[i], std::min (edges[i + 1], ny) });

    const int M = (L - 1) / 2;
    H.assign (bandSpec.size(), {});

    for (size_t b = 0; b < bandSpec.size(); ++b)
    {
        std::vector<cx> h ((size_t) nfft, cx (0.0f, 0.0f));
        const double f1 = bandSpec[b].first  / fs;   // normalised, cycles/sample
        const double f2 = bandSpec[b].second / fs;

        for (int i = 0; i < L; ++i)
        {
            const int k = i - M;
            auto sinc = [] (double x) { return (std::fabs (x) < 1e-9) ? 1.0 : std::sin (x) / x; };
            const double lp2 = 2.0 * f2 * sinc (2.0 * 3.14159265358979 * f2 * k);
            const double lp1 = 2.0 * f1 * sinc (2.0 * 3.14159265358979 * f1 * k);
            const double wnd = 0.54 - 0.46 * std::cos (2.0 * 3.14159265358979 * (double) i / (double) (L - 1));
            h[(size_t) i] = cx ((float) ((lp2 - lp1) * wnd), 0.0f);
        }
        fft (h, false);
        H[b] = std::move (h);
    }
}

void BandLoss::prepare (double sampleRate, int numSamples)
{
    fs = sampleRate;
    N  = std::max (256, numSamples);

    win = std::min (1024, std::max (64, N / 16));
    hop = std::max (16, win / 4);
    frames = std::max (1, (N - win) / hop + 1);

    L = 513;
    if (N < 4096) L = 129;

    nfft = 1;
    while (nfft < N + 2 * L) nfft <<= 1;

    window.resize ((size_t) win);
    for (int i = 0; i < win; ++i)
        window[(size_t) i] = 0.5f - 0.5f * std::cos (2.0f * 3.14159265358979f * (float) i / (float) win);

    designBands();

    spec.assign ((size_t) nfft, cx (0.0f, 0.0f));
    scratch.assign ((size_t) nfft, cx (0.0f, 0.0f));
    accum.assign ((size_t) nfft, cx (0.0f, 0.0f));
    bandSig.assign ((size_t) N, 0.0f);
    dBand.assign ((size_t) N, 0.0f);
}

void BandLoss::bandFilter (const std::vector<cx>& spectrumIn, int band, std::vector<float>& out) const
{
    for (int i = 0; i < nfft; ++i) scratch[(size_t) i] = spectrumIn[(size_t) i] * H[(size_t) band][(size_t) i];
    fft (scratch, true);
    out.assign ((size_t) N, 0.0f);
    for (int n = 0; n < N; ++n) out[(size_t) n] = scratch[(size_t) n].real();
}

void BandLoss::setTarget (const std::vector<float>& targetIR)
{
    std::fill (spec.begin(), spec.end(), cx (0.0f, 0.0f));
    const int copy = std::min ((int) targetIR.size(), N);
    for (int n = 0; n < copy; ++n) spec[(size_t) n] = cx (targetIR[(size_t) n], 0.0f);
    fft (spec, false);

    const int B = numBands();
    targetE.assign ((size_t) B, {});
    targetLogE.assign ((size_t) B, {});
    frameWeight.assign ((size_t) B, {});
    t60.assign ((size_t) B, 1.0f);

    for (int b = 0; b < B; ++b)
    {
        bandFilter (spec, b, bandSig);

        std::vector<float> E ((size_t) frames, 0.0f);
        for (int m = 0; m < frames; ++m)
        {
            double acc = 0.0;
            const int s = m * hop;
            for (int i = 0; i < win && s + i < N; ++i)
            {
                const float v = bandSig[(size_t) (s + i)];
                acc += (double) window[(size_t) i] * (double) v * (double) v;
            }
            E[(size_t) m] = (float) acc;
        }

        float peak = 0.0f;
        for (float v : E) peak = std::max (peak, v);
        const float floorE = peak * 1e-6f;      // 60 dB below the loudest frame

        std::vector<float> lg ((size_t) frames), w ((size_t) frames);
        for (int m = 0; m < frames; ++m)
        {
            lg[(size_t) m] = std::log (E[(size_t) m] + kEps);
            const bool audible = E[(size_t) m] > floorE;
            const float tSec = (float) (m * hop) / (float) fs;
            const float early = 1.0f + 2.0f * std::exp (-tSec / 0.05f);   // weight the first 50 ms
            w[(size_t) m] = audible ? early : 0.05f;
        }

        // Least-squares slope of log10 energy over the audible frames -> T60.
        double sx = 0, sy = 0, sxx = 0, sxy = 0, cnt = 0;
        for (int m = 0; m < frames; ++m)
        {
            if (E[(size_t) m] <= floorE) continue;
            const double x = (double) (m * hop) / fs;
            const double y = 10.0 * std::log10 ((double) E[(size_t) m] + 1e-30);
            sx += x; sy += y; sxx += x * x; sxy += x * y; cnt += 1.0;
        }
        float est = 1.0f;
        if (cnt > 3.0)
        {
            const double den = cnt * sxx - sx * sx;
            if (std::fabs (den) > 1e-12)
            {
                const double slope = (cnt * sxy - sx * sy) / den;   // dB per second
                if (slope < -1e-3) est = (float) (-60.0 / slope);
            }
        }
        t60[(size_t) b] = std::max (0.05f, std::min (20.0f, est));

        targetE[(size_t) b]     = std::move (E);
        targetLogE[(size_t) b]  = std::move (lg);
        frameWeight[(size_t) b] = std::move (w);
    }
}

float BandLoss::evaluate (const std::vector<float>& modelIR, std::vector<float>& dJdy)
{
    dJdy.assign ((size_t) N, 0.0f);
    if (targetLogE.empty()) return 0.0f;

    std::fill (spec.begin(), spec.end(), cx (0.0f, 0.0f));
    const int copy = std::min ((int) modelIR.size(), N);
    for (int n = 0; n < copy; ++n) spec[(size_t) n] = cx (modelIR[(size_t) n], 0.0f);
    fft (spec, false);

    std::fill (accum.begin(), accum.end(), cx (0.0f, 0.0f));

    const int B = numBands();
    double J = 0.0, wsum = 0.0;

    for (int b = 0; b < B; ++b)
    {
        bandFilter (spec, b, bandSig);

        std::vector<float> E ((size_t) frames, 0.0f);
        for (int m = 0; m < frames; ++m)
        {
            double acc = 0.0;
            const int s = m * hop;
            for (int i = 0; i < win && s + i < N; ++i)
            {
                const float v = bandSig[(size_t) (s + i)];
                acc += (double) window[(size_t) i] * (double) v * (double) v;
            }
            E[(size_t) m] = (float) acc;
        }

        std::fill (dBand.begin(), dBand.end(), 0.0f);

        for (int m = 0; m < frames; ++m)
        {
            const float w  = frameWeight[(size_t) b][(size_t) m];
            const float d  = std::log (E[(size_t) m] + kEps) - targetLogE[(size_t) b][(size_t) m];
            J    += (double) w * (double) d * (double) d;
            wsum += (double) w;

            // dJ/dE = 2 w d / (E + eps);  dE/dy_b[n] = 2 window[i] y_b[n]
            const float dE = 2.0f * w * d / (E[(size_t) m] + kEps);
            const int s = m * hop;
            for (int i = 0; i < win && s + i < N; ++i)
                dBand[(size_t) (s + i)] += dE * 2.0f * window[(size_t) i] * bandSig[(size_t) (s + i)];
        }

        // transpose of the band convolution: correlate with the same kernel
        std::fill (scratch.begin(), scratch.end(), cx (0.0f, 0.0f));
        for (int n = 0; n < N; ++n) scratch[(size_t) n] = cx (dBand[(size_t) n], 0.0f);
        fft (scratch, false);
        for (int i = 0; i < nfft; ++i)
            accum[(size_t) i] += scratch[(size_t) i] * std::conj (H[(size_t) b][(size_t) i]);
    }

    fft (accum, true);
    const float norm = (float) (wsum > 0.0 ? 1.0 / wsum : 1.0);
    for (int n = 0; n < N; ++n) dJdy[(size_t) n] = accum[(size_t) n].real() * norm;

    return (float) (J * (double) norm);
}

float BandLoss::targetT60 (int band) const
{
    if (band < 0 || band >= (int) t60.size()) return 1.0f;
    return t60[(size_t) band];
}

float BandLoss::targetT60Low() const
{
    if (t60.empty()) return 1.5f;
    const int b = std::min ((int) t60.size() - 1, 1);
    return t60[(size_t) b];
}

float BandLoss::targetT60High() const
{
    if (t60.empty()) return 0.6f;
    return t60.back();
}

} // namespace arbor
