// ArborVerb - Core/Mesh.h
//
// A scattering-junction digital waveguide mesh on an ArborGraph, plus the
// exact reverse-mode gradient of a scalar loss with respect to its per-edge
// gains and its input/output tap weights.
//
// Forward, per sample, at every node j of degree d:
//     p_J = (2/d) * sum(incoming) + b_j * u
//     outgoing on port k = p_J - incoming_k
// then each outgoing wave passes a one-pole attenuator and a delay line.
// That scattering is lossless, so with attenuator gains <= 1 the mesh is
// unconditionally stable - no eigenvalue check, no clamping.
//
// Backward: the network is linear and its scattering matrix is symmetric,
// so its transpose is the same mesh with every delay line reversed. The
// gradient for EVERY edge falls out of one backward pass as the correlation
// of the forward wave on an edge with the adjoint wave on the same edge.
// Verified against central finite differences in Tests/core_test.cpp.
#pragma once
#include "ArborGraph.h"
#include <vector>

namespace arbor {

struct MeshParams {
    std::vector<float> edgeGain;   // per-edge correction, 1.0 = the closed-form design
    std::vector<float> inWeight;   // one per injection node
    std::vector<float> outWeight;  // one per output tap node
};

class Mesh {
public:
    // ---- setup -------------------------------------------------------
    void build (const ArborGraph& graph, double sampleRate, int numIn = 4, int numOut = 4);

    // Closed-form Jot attenuator design: hits the requested reverberation
    // time at low frequency and at Nyquist. No optimisation involved - this
    // part of the problem has an exact answer and does not need a gradient.
    void setDecay (float t60Low, float t60High);

    void  setParams (const MeshParams& p);
    const MeshParams& getParams() const { return params; }
    MeshParams defaultParams() const;

    void reset();

    // ---- realtime ----------------------------------------------------
    // Ear nodes colour the output by where you are standing without
    // disturbing the fitted response; earGain 0 gives the fit exactly.
    void setEars (int leftNode, int rightNode, float earGain);
    void processStereo (const float* inL, const float* inR,
                        float* outL, float* outR, int numSamples);

    // Per-node wave energy, smoothed, for the display. Safe to read from
    // the message thread; it is only ever written by the audio thread.
    const std::vector<float>& nodeEnergy() const { return energy; }

    // ---- offline -----------------------------------------------------
    // Impulse response of the fitted (mono) path. If storeForGradient is
    // true the internal wave history is kept so gradient() can run.
    void renderIR (int numSamples, std::vector<float>& out, bool storeForGradient);

    // Given dJ/dy for every sample of the last rendered IR, fill grad with
    // dJ/dparam for every trainable scalar. Layout matches flatten()/unflatten().
    void gradient (const std::vector<float>& dJdy, std::vector<float>& grad);

    int  numParams() const;
    void flatten   (const MeshParams& p, std::vector<float>& v) const;
    void unflatten (const std::vector<float>& v, MeshParams& p) const;

    int numNodes() const { return (int) twoOverDeg.size(); }
    int numEdges() const { return (int) delay.size(); }
    const std::vector<int>& inputNodes()  const { return inNodes; }
    const std::vector<int>& outputNodes() const { return outNodes; }

    // Longest gradient-render length this build can service without
    // reallocating (set by the last renderIR with storeForGradient).
    int storedLength() const { return storedN; }

private:
    void stepRead();
    void stepWrite (float u);

    // topology, flattened for the audio thread
    std::vector<int>   delay, bufOffset, pos, bpos;
    std::vector<int>   edgeA, edgeB;
    std::vector<float> twoOverDeg;
    std::vector<int>   portEdge, portEnd, portStart, portCount;   // CSR over nodes

    // per-edge closed-form attenuator
    std::vector<float> g, aCoef, b0;                              // b0 = (1-a)*g

    // state
    std::vector<float> buffer, bbuffer;   // forward / adjoint delay lines
    std::vector<float> arr, st, sb, obar; // size 2*E, indexed 2*edge + dir
    std::vector<float> pJ, pbarJ, energy;

    // stored forward history for the adjoint
    std::vector<float> vHist;             // 2*E * storedN
    std::vector<float> pJHist;            // numOut * storedN
    int storedN = 0;

    MeshParams params;
    std::vector<int> inNodes, outNodes;
    std::vector<float> inGainNode, outGainNode;   // scattered per-node copies

    int   earL = 0, earR = 0;
    float earGain = 0.0f;
    double fs = 48000.0;
};

} // namespace arbor
