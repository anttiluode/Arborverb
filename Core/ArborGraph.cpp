#include "ArborGraph.h"
#include <cmath>
#include <algorithm>

namespace arbor {

float Rng::normal()
{
    float u1 = uniform(); if (u1 < 1e-7f) u1 = 1e-7f;
    float u2 = uniform();
    return std::sqrt (-2.0f * std::log (u1)) * std::cos (6.2831853f * u2);
}

static bool isPrime (int n)
{
    if (n < 2) return false;
    if (n % 2 == 0) return n == 2;
    for (int d = 3; d * d <= n; d += 2) if (n % d == 0) return false;
    return true;
}

int nearestPrime (int n)
{
    n = std::max (3, std::min (4093, n));
    for (int r = 0; r < 4096; ++r)
    {
        if (isPrime (n - r) && n - r >= 3) return n - r;
        if (isPrime (n + r) && n + r <= 4093) return n + r;
    }
    return 3;
}

void ArborGraph::addEdge (int a, int b, float sizeScale)
{
    Edge e;
    e.a = a; e.b = b;
    const float dx = nodes[(size_t) a].x - nodes[(size_t) b].x;
    const float dy = nodes[(size_t) a].y - nodes[(size_t) b].y;
    e.length = std::sqrt (dx * dx + dy * dy);
    e.delay  = nearestPrime ((int) std::lround (e.length * sizeScale));

    const int idx = (int) edges.size();
    edges.push_back (e);
    nodes[(size_t) a].ports.push_back ({ idx, 0 });
    nodes[(size_t) b].ports.push_back ({ idx, 1 });
}

void ArborGraph::grow (int cells, float loopProb, float sizeScale, uint32_t seed)
{
    nodes.clear();
    edges.clear();
    sizeScaleUsed = sizeScale;
    lastLoopProb  = loopProb;

    Node root;
    root.x = 0.0f; root.y = 0.0f; root.angle = -1.5707963f; root.depth = 0;
    nodes.push_back (root);

    extend (std::max (1, cells) - 1, loopProb, sizeScale, seed);
}

void ArborGraph::extend (int extra, float loopProb, float sizeScale, uint32_t seed)
{
    if (nodes.empty()) { grow (std::max (1, extra), loopProb, sizeScale, seed); return; }

    sizeScaleUsed = sizeScale;
    lastLoopProb  = loopProb;

    Rng rng (seed * 2654435761u + (uint32_t) nodes.size() * 40503u + 7u);
    const int firstNew = (int) nodes.size();

    for (int i = 0; i < extra; ++i)
    {
        // Prefer tips (degree 1) so the body keeps reaching outward, but let
        // interior nodes sprout occasionally so it branches rather than snakes.
        int parent = -1;
        for (int attempt = 0; attempt < 24; ++attempt)
        {
            const int cand = rng.index ((int) nodes.size());
            const int deg  = degree (cand);
            const float keep = (deg <= 1) ? 1.0f : (deg == 2 ? 0.35f : 0.10f);
            if (rng.uniform() < keep) { parent = cand; break; }
        }
        if (parent < 0) parent = rng.index ((int) nodes.size());

        const Node& p = nodes[(size_t) parent];
        const bool branching = degree (parent) >= 2;
        const float turn = branching ? rng.range (-1.05f, 1.05f) : 0.45f * rng.normal();

        Node c;
        c.angle = p.angle + turn;
        c.depth = p.depth + 1;
        const float len = std::max (4.0f, 26.0f * std::exp (-0.035f * (float) c.depth) * rng.range (0.7f, 1.35f));
        c.x = p.x + std::cos (c.angle) * len;
        c.y = p.y + std::sin (c.angle) * len;

        nodes.push_back (c);
        addEdge (parent, (int) nodes.size() - 1, sizeScale);
    }

    closeLoops (loopProb, sizeScale, rng, firstNew);
}

void ArborGraph::closeLoops (float loopProb, float sizeScale, Rng& rng, int fromNode)
{
    if (loopProb <= 0.0f) return;

    const int n = (int) nodes.size();
    const int wanted = (int) std::lround (loopProb * (float) (n - fromNode));

    for (int k = 0; k < wanted * 6 && k < 4000; ++k)
    {
        const int i = fromNode + rng.index (std::max (1, n - fromNode));
        const int j = rng.index (n);
        if (i == j) continue;

        // Do not double up an edge that already exists.
        bool exists = false;
        for (auto& pt : nodes[(size_t) i].ports)
            if (other (pt.edge, pt.end) == j) { exists = true; break; }
        if (exists) continue;

        const float dx = nodes[(size_t) i].x - nodes[(size_t) j].x;
        const float dy = nodes[(size_t) i].y - nodes[(size_t) j].y;
        const float d  = std::sqrt (dx * dx + dy * dy);
        if (d < 6.0f || d > 90.0f) continue;   // only close plausibly near pairs

        addEdge (i, j, sizeScale);
        if ((int) edges.size() > 8 * n) break;
    }
}

void ArborGraph::rescaleDelays (float sizeScale)
{
    sizeScaleUsed = sizeScale;
    for (auto& e : edges)
        e.delay = nearestPrime ((int) std::lround (e.length * sizeScale));
}

int ArborGraph::maxDelay() const
{
    int m = 3;
    for (auto& e : edges) m = std::max (m, e.delay);
    return m;
}

std::vector<int> ArborGraph::spreadNodes (int count) const
{
    std::vector<int> out;
    if (nodes.empty() || count <= 0) return out;

    // Greedy farthest-point sampling from the root: gives a handful of taps
    // that are geometrically far apart, so their transfer histories differ.
    std::vector<float> best ((size_t) nodes.size(), 1e30f);
    out.push_back (0);
    for (size_t i = 0; i < nodes.size(); ++i)
    {
        const float dx = nodes[i].x - nodes[0].x, dy = nodes[i].y - nodes[0].y;
        best[i] = std::sqrt (dx * dx + dy * dy);
    }

    while ((int) out.size() < count && out.size() < nodes.size())
    {
        int pick = 0; float bd = -1.0f;
        for (size_t i = 0; i < nodes.size(); ++i)
            if (best[i] > bd) { bd = best[i]; pick = (int) i; }

        out.push_back (pick);
        for (size_t i = 0; i < nodes.size(); ++i)
        {
            const float dx = nodes[i].x - nodes[(size_t) pick].x;
            const float dy = nodes[i].y - nodes[(size_t) pick].y;
            best[i] = std::min (best[i], std::sqrt (dx * dx + dy * dy));
        }
        best[(size_t) pick] = -1.0f;
    }
    return out;
}

} // namespace arbor
