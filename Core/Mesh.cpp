#include "Mesh.h"
#include <cmath>
#include <algorithm>
#include <cassert>

namespace arbor {

void Mesh::build (const ArborGraph& graph, double sampleRate, int numIn, int numOut)
{
    fs = sampleRate;

    const int N = (int) graph.nodes.size();
    const int E = (int) graph.edges.size();

    delay.resize ((size_t) E);
    bufOffset.resize ((size_t) E);
    pos.assign ((size_t) E, 0);
    bpos.assign ((size_t) E, 0);
    edgeA.resize ((size_t) E);
    edgeB.resize ((size_t) E);

    int total = 0;
    for (int e = 0; e < E; ++e)
    {
        delay[(size_t) e]     = std::max (1, graph.edges[(size_t) e].delay);
        edgeA[(size_t) e]     = graph.edges[(size_t) e].a;
        edgeB[(size_t) e]     = graph.edges[(size_t) e].b;
        bufOffset[(size_t) e] = total;
        total += 2 * delay[(size_t) e];
    }

    buffer.assign ((size_t) total, 0.0f);
    bbuffer.assign ((size_t) total, 0.0f);

    twoOverDeg.resize ((size_t) N);
    portStart.resize ((size_t) N);
    portCount.resize ((size_t) N);
    portEdge.clear(); portEnd.clear();
    portEdge.reserve ((size_t) (2 * E));
    portEnd.reserve  ((size_t) (2 * E));

    for (int j = 0; j < N; ++j)
    {
        const auto& ports = graph.nodes[(size_t) j].ports;
        portStart[(size_t) j] = (int) portEdge.size();
        portCount[(size_t) j] = (int) ports.size();
        twoOverDeg[(size_t) j] = ports.empty() ? 0.0f : 2.0f / (float) ports.size();
        for (auto& p : ports) { portEdge.push_back (p.edge); portEnd.push_back (p.end); }
    }

    arr.assign  ((size_t) (2 * E), 0.0f);
    st.assign   ((size_t) (2 * E), 0.0f);
    sb.assign   ((size_t) (2 * E), 0.0f);
    obar.assign ((size_t) (2 * E), 0.0f);
    pJ.assign   ((size_t) N, 0.0f);
    pbarJ.assign((size_t) N, 0.0f);
    energy.assign ((size_t) N, 0.0f);

    g.assign     ((size_t) E, 1.0f);
    aCoef.assign ((size_t) E, 0.0f);
    b0.assign    ((size_t) E, 1.0f);

    // Injection and tap sites, spread as far apart as the body allows.
    auto spread = graph.spreadNodes (numIn + numOut);
    inNodes.clear(); outNodes.clear();
    for (int i = 0; i < (int) spread.size(); ++i)
        ((i % 2 == 0) ? inNodes : outNodes).push_back (spread[(size_t) i]);
    while ((int) inNodes.size()  > numIn)  inNodes.pop_back();
    while ((int) outNodes.size() > numOut) outNodes.pop_back();
    if (inNodes.empty())  inNodes.push_back (0);
    if (outNodes.empty()) outNodes.push_back (N > 1 ? N - 1 : 0);

    earL = outNodes.front();
    earR = outNodes.back();

    setDecay (2.0f, 0.9f);
    setParams (defaultParams());
    storedN = 0;
    vHist.clear(); pJHist.clear();
    reset();
}

MeshParams Mesh::defaultParams() const
{
    MeshParams p;
    p.edgeGain.assign ((size_t) numEdges(), 1.0f);
    p.inWeight.assign (inNodes.size(), 1.0f);
    p.outWeight.assign (outNodes.size(), 1.0f / (float) std::max<size_t> (1, outNodes.size()));
    return p;
}

void Mesh::setDecay (float t60Low, float t60High)
{
    t60Low  = std::max (0.05f, t60Low);
    t60High = std::max (0.02f, std::min (t60High, t60Low));   // HF must not outlive LF

    for (size_t e = 0; e < delay.size(); ++e)
    {
        const double D = (double) delay[e];
        const double gLo = std::pow (10.0, -3.0 * D / (fs * (double) t60Low));
        const double gHi = std::pow (10.0, -3.0 * D / (fs * (double) t60High));
        double r = gHi / gLo;                       // wanted Nyquist/DC ratio
        r = std::max (1e-4, std::min (0.9999, r));

        const double a = (1.0 - r) / (1.0 + r);     // one-pole giving exactly that ratio
        g[e]     = (float) gLo;
        aCoef[e] = (float) a;
        b0[e]    = (float) ((1.0 - a) * gLo);
    }
}

void Mesh::setParams (const MeshParams& p)
{
    params = p;
    params.edgeGain.resize ((size_t) numEdges(), 1.0f);
    params.inWeight.resize (inNodes.size(), 0.0f);
    params.outWeight.resize (outNodes.size(), 0.0f);

    inGainNode.assign ((size_t) numNodes(), 0.0f);
    outGainNode.assign ((size_t) numNodes(), 0.0f);
    for (size_t i = 0; i < inNodes.size(); ++i)
        inGainNode[(size_t) inNodes[i]] += params.inWeight[i];
    for (size_t i = 0; i < outNodes.size(); ++i)
        outGainNode[(size_t) outNodes[i]] += params.outWeight[i];
}

void Mesh::reset()
{
    std::fill (buffer.begin(),  buffer.end(),  0.0f);
    std::fill (bbuffer.begin(), bbuffer.end(), 0.0f);
    std::fill (st.begin(),  st.end(),  0.0f);
    std::fill (sb.begin(),  sb.end(),  0.0f);
    std::fill (arr.begin(), arr.end(), 0.0f);
    std::fill (pJ.begin(),  pJ.end(),  0.0f);
    std::fill (energy.begin(), energy.end(), 0.0f);
    std::fill (pos.begin(),  pos.end(),  0);
    std::fill (bpos.begin(), bpos.end(), 0);
}

void Mesh::setEars (int leftNode, int rightNode, float gainAmount)
{
    const int N = numNodes();
    earL = std::max (0, std::min (N - 1, leftNode));
    earR = std::max (0, std::min (N - 1, rightNode));
    earGain = gainAmount;
}

// ---------------------------------------------------------------- forward

inline void Mesh::stepRead()
{
    const int E = numEdges();
    for (int e = 0; e < E; ++e)
    {
        const int off = bufOffset[(size_t) e];
        const int D   = delay[(size_t) e];
        const int p   = pos[(size_t) e];
        arr[(size_t) (2 * e)]     = buffer[(size_t) (off + p)];
        arr[(size_t) (2 * e + 1)] = buffer[(size_t) (off + D + p)];
    }
}

inline void Mesh::stepWrite (float /*u*/)
{
    const int N = numNodes();
    for (int j = 0; j < N; ++j)
    {
        const int s = portStart[(size_t) j], c = portCount[(size_t) j];
        const float p = pJ[(size_t) j];
        for (int k = 0; k < c; ++k)
        {
            const int e   = portEdge[(size_t) (s + k)];
            const int end = portEnd[(size_t) (s + k)];
            const float o = p - arr[(size_t) (2 * e + (1 - end))];
            const size_t idx = (size_t) (2 * e + end);
            st[idx] = b0[(size_t) e] * o + aCoef[(size_t) e] * st[idx];
            buffer[(size_t) (bufOffset[(size_t) e] + end * delay[(size_t) e] + pos[(size_t) e])]
                = params.edgeGain[(size_t) e] * st[idx];
        }
    }
    for (size_t e = 0; e < delay.size(); ++e)
    {
        int p = pos[e] + 1;
        pos[e] = (p >= delay[e]) ? 0 : p;
    }
}

void Mesh::processStereo (const float* inL, const float* inR,
                          float* outL, float* outR, int numSamples)
{
    const int N = numNodes();
    const int nIn = (int) inNodes.size();
    const int half = std::max (1, nIn / 2);

    for (int n = 0; n < numSamples; ++n)
    {
        stepRead();

        // node update, with L injected into the first half of the sites and
        // R into the second half so a stereo source stays wide
        for (int j = 0; j < N; ++j)
        {
            const int s = portStart[(size_t) j], c = portCount[(size_t) j];
            float acc = 0.0f;
            for (int k = 0; k < c; ++k)
            {
                const int e   = portEdge[(size_t) (s + k)];
                const int end = portEnd[(size_t) (s + k)];
                acc += arr[(size_t) (2 * e + (1 - end))];
            }
            pJ[(size_t) j] = twoOverDeg[(size_t) j] * acc;
        }

        for (int i = 0; i < nIn; ++i)
        {
            const float drive = (i < half ? inL[n] : inR[n]);
            pJ[(size_t) inNodes[(size_t) i]] += params.inWeight[(size_t) i] * drive;
        }

        float fitted = 0.0f;
        for (size_t i = 0; i < outNodes.size(); ++i)
            fitted += params.outWeight[i] * pJ[(size_t) outNodes[i]];

        outL[n] = fitted + earGain * pJ[(size_t) earL];
        outR[n] = fitted + earGain * pJ[(size_t) earR];

        // cheap display envelope
        if ((n & 63) == 0)
            for (int j = 0; j < N; ++j)
            {
                const float a = std::fabs (pJ[(size_t) j]);
                energy[(size_t) j] += 0.08f * (a - energy[(size_t) j]);
            }

        stepWrite (0.0f);
    }
}

void Mesh::renderIR (int numSamples, std::vector<float>& out, bool storeForGradient)
{
    reset();
    out.assign ((size_t) numSamples, 0.0f);

    const int N = numNodes();
    const int E = numEdges();
    const int nOut = (int) outNodes.size();

    if (storeForGradient)
    {
        // resize, not assign: re-zeroing tens of megabytes every iteration
        // costs more than the whole render does.
        storedN = numSamples;
        vHist.resize  ((size_t) (2 * E) * (size_t) numSamples);
        pJHist.resize ((size_t) nOut * (size_t) numSamples);
    }

    for (int n = 0; n < numSamples; ++n)
    {
        stepRead();

        for (int j = 0; j < N; ++j)
        {
            const int s = portStart[(size_t) j], c = portCount[(size_t) j];
            float acc = 0.0f;
            for (int k = 0; k < c; ++k)
            {
                const int e   = portEdge[(size_t) (s + k)];
                const int end = portEnd[(size_t) (s + k)];
                acc += arr[(size_t) (2 * e + (1 - end))];
            }
            pJ[(size_t) j] = twoOverDeg[(size_t) j] * acc;
        }

        const float u = (n == 0) ? 1.0f : 0.0f;
        for (size_t i = 0; i < inNodes.size(); ++i)
            pJ[(size_t) inNodes[i]] += params.inWeight[i] * u;

        float y = 0.0f;
        for (int i = 0; i < nOut; ++i)
        {
            const float pv = pJ[(size_t) outNodes[(size_t) i]];
            y += params.outWeight[(size_t) i] * pv;
            if (storeForGradient) pJHist[(size_t) i * (size_t) numSamples + (size_t) n] = pv;
        }
        out[(size_t) n] = y;

        stepWrite (u);

        if (storeForGradient)
        {
            float* dst = &vHist[(size_t) (2 * E) * (size_t) n];
            for (int i = 0; i < 2 * E; ++i) dst[i] = st[(size_t) i];
        }
    }
}

// ---------------------------------------------------------------- adjoint

void Mesh::gradient (const std::vector<float>& dJdy, std::vector<float>& grad)
{
    const int E = numEdges();
    const int N = numNodes();
    const int nOut = (int) outNodes.size();
    const int nIn  = (int) inNodes.size();
    const int T = std::min ((int) dJdy.size(), storedN);

    grad.assign ((size_t) numParams(), 0.0f);
    if (T <= 0) return;

    std::fill (bbuffer.begin(), bbuffer.end(), 0.0f);
    std::fill (sb.begin(), sb.end(), 0.0f);
    std::fill (bpos.begin(), bpos.end(), 0);

    std::vector<float> zbar ((size_t) (2 * E), 0.0f);

    float* gEdge = grad.data();
    float* gIn   = grad.data() + E;
    float* gOut  = grad.data() + E + nIn;

    for (int n = T - 1; n >= 0; --n)
    {
        // 1. read the adjoint delay lines: this is the arrival adjoint that
        //    was written D samples ago in reversed time, i.e. at time n + D
        for (int e = 0; e < E; ++e)
        {
            const int off = bufOffset[(size_t) e];
            const int D   = delay[(size_t) e];
            const int p   = bpos[(size_t) e];
            zbar[(size_t) (2 * e)]     = bbuffer[(size_t) (off + p)];
            zbar[(size_t) (2 * e + 1)] = bbuffer[(size_t) (off + D + p)];
        }

        // 2. transpose of the one-pole attenuator (same filter, run anticausally)
        for (int i = 0; i < 2 * E; ++i)
        {
            const int e = i >> 1;
            sb[(size_t) i] = params.edgeGain[(size_t) e] * zbar[(size_t) i]
                           + aCoef[(size_t) e] * sb[(size_t) i];
            obar[(size_t) i] = b0[(size_t) e] * sb[(size_t) i];
        }

        // 3. node adjoint: the loss reaches p_J through the output tap and
        //    through every outgoing port
        const float yb = dJdy[(size_t) n];
        for (int j = 0; j < N; ++j)
        {
            const int s = portStart[(size_t) j], c = portCount[(size_t) j];
            float pb = outGainNode[(size_t) j] * yb;
            for (int k = 0; k < c; ++k)
            {
                const int e   = portEdge[(size_t) (s + k)];
                const int end = portEnd[(size_t) (s + k)];   // outgoing dir from j
                pb += obar[(size_t) (2 * e + end)];
            }
            pbarJ[(size_t) j] = pb;
        }

        // 4. push into the adjoint delay lines, from the node the wave arrives at
        for (int e = 0; e < E; ++e)
        {
            const int off = bufOffset[(size_t) e];
            const int D   = delay[(size_t) e];
            const int p   = bpos[(size_t) e];
            for (int dir = 0; dir < 2; ++dir)
            {
                const int head = (dir == 0) ? edgeB[(size_t) e] : edgeA[(size_t) e];
                const float w = twoOverDeg[(size_t) head] * pbarJ[(size_t) head]
                              - obar[(size_t) (2 * e + (1 - dir))];
                bbuffer[(size_t) (off + dir * D + p)] = w;
            }
        }

        // 5. accumulate parameter gradients
        const float* vn = &vHist[(size_t) (2 * E) * (size_t) n];
        for (int e = 0; e < E; ++e)
            gEdge[e] += zbar[(size_t) (2 * e)]     * vn[2 * e]
                      + zbar[(size_t) (2 * e + 1)] * vn[2 * e + 1];

        for (int i = 0; i < nOut; ++i)
            gOut[i] += yb * pJHist[(size_t) i * (size_t) storedN + (size_t) n];

        if (n == 0)   // the drive is a unit impulse at n = 0
            for (int i = 0; i < nIn; ++i)
                gIn[i] += pbarJ[(size_t) inNodes[(size_t) i]];

        for (int e = 0; e < E; ++e)
        {
            int p = bpos[(size_t) e] + 1;
            bpos[(size_t) e] = (p >= delay[(size_t) e]) ? 0 : p;
        }
    }
}

int Mesh::numParams() const
{
    return numEdges() + (int) inNodes.size() + (int) outNodes.size();
}

void Mesh::flatten (const MeshParams& p, std::vector<float>& v) const
{
    v.clear();
    v.insert (v.end(), p.edgeGain.begin(),  p.edgeGain.end());
    v.insert (v.end(), p.inWeight.begin(),  p.inWeight.end());
    v.insert (v.end(), p.outWeight.begin(), p.outWeight.end());
}

void Mesh::unflatten (const std::vector<float>& v, MeshParams& p) const
{
    const size_t E = (size_t) numEdges();
    p.edgeGain.assign  (v.begin(), v.begin() + (long) E);
    p.inWeight.assign  (v.begin() + (long) E, v.begin() + (long) (E + inNodes.size()));
    p.outWeight.assign (v.begin() + (long) (E + inNodes.size()),
                        v.begin() + (long) (E + inNodes.size() + outNodes.size()));
}

} // namespace arbor
