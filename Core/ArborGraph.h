// ArborVerb - Core/ArborGraph.h
// The grown dendrite. Pure C++17, no JUCE, no dependencies.
//
// A graph of nodes joined by edges. Each edge becomes a bidirectional
// delay-line pair in the waveguide mesh; its delay is set by the physical
// length of the branch, snapped to a prime so the modes do not pile up.
#pragma once
#include <vector>
#include <cstdint>

namespace arbor {

struct Edge {
    int a = 0, b = 0;      // endpoint node indices
    int delay = 3;         // one-way delay in samples
    float length = 0.0f;   // geometric length (for drawing / delay derivation)
};

// One incidence record: "edge e touches me, and I am its endpoint `end`".
struct Port {
    int edge = 0;
    int end = 0;           // 0 => this node is edge.a, 1 => this node is edge.b
};

struct Node {
    float x = 0.0f, y = 0.0f;
    float angle = 0.0f;    // growth heading, kept so children continue smoothly
    int depth = 0;
    std::vector<Port> ports;
};

// Deterministic tiny RNG so a seed always reproduces a body exactly.
class Rng {
public:
    explicit Rng (uint32_t s = 1u) : state (s ? s : 1u) {}
    uint32_t next()  { state ^= state << 13; state ^= state >> 17; state ^= state << 5; return state; }
    float uniform()  { return (next() >> 8) * (1.0f / 16777216.0f); }          // [0,1)
    float range (float lo, float hi) { return lo + (hi - lo) * uniform(); }
    float normal();                                                            // Box-Muller
    int   index (int n) { return (int) (next() % (uint32_t) (n > 0 ? n : 1)); }
private:
    uint32_t state;
};

class ArborGraph {
public:
    std::vector<Node> nodes;
    std::vector<Edge> edges;

    // Grow a fresh body.
    //   cells     - how many nodes to grow (the root counts as one)
    //   loopProb  - 0 gives a pure tree; higher values close loops into a mesh
    //   sizeScale - multiplies every edge delay (the "Size" knob)
    //   seed      - reproducibility
    void grow (int cells, float loopProb, float sizeScale, uint32_t seed);

    // Append `extra` cells to an existing body without disturbing what is
    // already there. Node and edge indices already handed out stay valid,
    // which is what lets the mesh grow without dropping its tail.
    void extend (int extra, float loopProb, float sizeScale, uint32_t seed);

    // Re-derive every delay from the stored geometry. Existing topology is
    // untouched; only Edge::delay changes.
    void rescaleDelays (float sizeScale);

    int  degree (int node) const { return (int) nodes[(size_t) node].ports.size(); }
    int  other  (int e, int end) const { return end == 0 ? edges[(size_t) e].b : edges[(size_t) e].a; }

    // Nodes spread as widely as possible over the body, used to place the
    // input injections and the fitted output taps.
    std::vector<int> spreadNodes (int count) const;

    // Longest one-way round trip in samples - useful for sizing buffers.
    int maxDelay() const;

private:
    void addEdge (int a, int b, float sizeScale);
    void closeLoops (float loopProb, float sizeScale, Rng& rng, int fromNode);
    float sizeScaleUsed = 1.0f;
    float lastLoopProb  = 0.0f;
};

// Nearest prime to n, clamped into [3, 4093]. Prime delay lengths keep the
// mesh's modes from coinciding, which is what stops it sounding metallic.
int nearestPrime (int n);

} // namespace arbor
