# ArborVerb

![pic](pic.png)

The 'fits itself to a room' is perhaps exaggarated. Depends on settings. Also you want less cells to make it 
work live. With lots of cells it chokes. 

**A grown waveguide mesh that fits itself to a room, using an exact gradient obtained by running the same medium backwards.**

VST3 / Standalone. C++17 + JUCE. No PyTorch, no autograd, no matrix library, no neural network.

---

## What it is

Load a recorded impulse response. ArborVerb grows a branching graph of delay lines, then tunes that graph's internal gains until it decays and colours like the recorded space. What you get back is not a 2 MB snapshot of a room — it is a few hundred scalars describing a **structure**, running at O(1) per sample.

Which means you can then do the three things convolution fundamentally cannot:

- **Walk around in it.** Drag the listening point to a different cell and the sound changes, because different cells on the same body have essentially uncorrelated transfer histories.
- **Resize it.** The Size knob rescales every branch delay. The room gets bigger. A convolution IR can only be stretched, which is not the same thing.
- **Morph between rooms** with no crossfade artefact, because two fitted presets are two points in the same continuous parameter space.

A preset is about a kilobyte, because growth is deterministic from a seed — the topology does not need to be stored, only the five numbers that generate it plus the fitted gains.

---

## Why it works, in four sentences

The mesh is a scattering-junction digital waveguide. At every node of degree *d*, `p_J = (2/d)·Σ(incoming)` and each outgoing port carries `p_J − incoming`. That scattering is lossless, so with attenuator gains ≤ 1 the whole network is **unconditionally stable** — no eigenvalue check, no clamping, no instability at any setting of any knob.

Its scattering matrix is symmetric, so the transpose of the network is *the same mesh with every delay line reversed*. That means the gradient of a loss with respect to **every edge at once** comes out of one backward pass, as the correlation of the forward wave on an edge with the adjoint wave on that same edge. This is the mechanism known in photonics as in-situ backpropagation (Hughes, Minkov, Shi & Fan, *Optica* 5, 864, 2018; realised in silicon by Pai et al., *Science* 380, 398, 2023). Here it is doing audio.

---

## The two-stage fit, and what each stage deserves credit for

This split is deliberate and the README states it plainly because it is the thing most easily oversold.

**Stage 1 — closed form.** Reverberation time per band has an exact answer: Jot's attenuator design. Given a target T60, the per-edge gain and one-pole coefficient follow directly from the edge's delay length. No optimisation. This gets the decay approximately right in a single analysis pass.

*The adjoint gets no credit for the decay curve.* If someone tells you gradient descent fitted the T60, they are describing arithmetic.

**Stage 2 — adjoint.** Everything the closed form cannot express — the early-reflection pattern, the modal colouration, how energy moves between bands over the first hundred milliseconds — is fitted by gradient descent on the exact gradient. This is where the machinery earns its place, and it is precisely the part the published research pipelines leave out. `RIR2FDN` (Dal Santo et al., DAFx24), the nearest academic relative, states in its own README that it does not handle early reflections and should be used to synthesise only the late tail.

Objective: multi-band **log energy envelope** distance, six bands, framed at ~21 ms, with the first 50 ms weighted 3×. Not a sample-wise waveform match — two rooms that sound identical have completely different sample values.

Trainable set: one gain correction per edge, plus the input injection and output tap weights. ~150–400 scalars for a typical body.

---

## Verification

`Tests/core_test.cpp` builds with no framework and runs four checks. Measured output on the reference build:

**1. Stability.** 60 cells, 120 branches, T60 set to 60 seconds (gains essentially unity), 4-second render. No NaN, peak 0.115, final-quarter peak 0.084 — no growth. Stability is structural, not tuned.

**2. The adjoint gradient equals central finite differences.** 78 parameters, step sweep:

| FD step | correlation | median rel. err | p90 |
|---|---|---|---|
| 1e-4 | 0.999998612 | 1.85e-3 | 1.09e-2 |
| 3e-4 | 0.999999813 | 5.29e-4 | 4.42e-3 |
| 1e-3 | 0.999999987 | 2.16e-4 | 8.61e-4 |
| **3e-3** | **0.999999998** | **7.78e-5** | **4.02e-4** |
| 1e-2 | 0.999999948 | 1.51e-4 | 1.06e-3 |
| 3e-2 | 0.999995693 | 1.16e-3 | 8.64e-3 |

The error traces a **V** with an interior minimum. That shape is the actual evidence: it means the disagreement is float32 roundoff at small steps and truncation at large steps, with nothing of its own in between. An approximate gradient would flatten out at its own error floor instead. A single step size proves nothing and the test does not report one.

**3. The loss gradient dJ/dy** matches finite differences to correlation 0.99999998 over 60 probed samples.

**4. End-to-end.** Synthetic target (band-shaped decaying noise plus a five-tap early reflection cluster), 90 cells, 141 edges, 149 parameters: loss 1.987 → 1.081 in 60 iterations, no divergence, and the fitted mesh still decays to 1.3e-22 after six seconds — far longer than it was fitted over.

---

## Measured cost

On one core of a modest cloud machine (a desktop core is several times faster):

| body | edges | params | fit time (120 iters, 0.5 s window) | loss reduction |
|---|---|---|---|---|
| 80 cells | 129 | 137 | 15.4 s | 51% |
| 160 cells | 255 | 263 | 25.7 s | 46% |
| 260 cells | 391 | 399 | 38.1 s | 57% |

Realtime: 255 edges renders **7.4× realtime stereo on one core** — roughly 13% of a core at 48 kHz. Default is 120 cells, which is comfortably cheaper. The fit runs on a background thread; audio keeps playing the current reverb throughout and the new gains are handed over only when the fit finishes.

---

## Build

```bash
git clone <this repo> ArborVerb && cd ArborVerb
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release -j
```

CMake fetches JUCE 8.0.6 automatically. To use a local checkout instead:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DARBORVERB_JUCE_PATH=/path/to/JUCE
```

Outputs a VST3 and a standalone app; `COPY_PLUGIN_AFTER_BUILD` installs the VST3 to the system folder.

**Tests without CMake or JUCE** (the core has no dependencies at all):

```bash
cd Tests
g++ -O2 -std=c++17 -I../Core core_test.cpp ../Core/*.cpp -o core_test && ./core_test
```

---

## Using it

1. **Load IR** — any WAV/AIFF/FLAC. Summed to mono, resampled, normalised, first 8 seconds used.
2. **Fit** — background thread, progress and live loss shown top right. Cancel any time.
3. **Drag on the body** to move the left listening point; **shift-drag** for the right. The `Ear` knob sets how much of that colouring is mixed in; at 0 you hear the fit exactly.
4. **Grow** rerolls the topology with a new seed. This discards the fit — the gains belong to specific edges.

| control | what it does |
|---|---|
| Mix | dry/wet |
| Decay | scales the fitted reverberation time |
| Damping | high-frequency T60 as a fraction of low — closed form, instant |
| Size | rescales every branch delay; the room gets bigger |
| Loops | 0 is a pure tree, higher closes branches into a mesh (denser, smoother) |
| Cells | body size; rebuilds the topology |
| Ear | how strongly the listening position colours the output |
| Drive | input level into the mesh |

Size and Cells rebuild the mesh on the worker thread. Size keeps the fit (same edges); Cells and Grow do not.

---

## Honest limits

- **The algorithm is not novel.** A scattering waveguide mesh is standard reverb architecture (Schroeder, Jot, Smith), and differentiable FDNs are an active 2023–2026 research area. What is unoccupied is parameterising one as a **grown spatial graph** with topology as the control surface and every cell available as a free listening point.
- **Branch delays are integers set by geometry, so they are not differentiable.** The fit tunes gains and taps with the topology frozen. To search topology, reroll with Grow and keep what you like. This is also what the FDN literature does.
- **This does not beat convolution at being convolution.** If you want an exact, static reproduction of a specific hall, use a convolution reverb — it will always be closer. ArborVerb trades exactness for a structure you can move around inside.
- **The fit is local.** Adam on a non-convex objective; different seeds land in different places. That is a feature for a creative tool and a limitation for a measurement tool.
- **`Fitter.cpp` clamps edge gain to 1.0**, which is the passivity ceiling given the closed-form design. This is what makes the optimiser incapable of producing an unstable reverb.

---

## Layout

```
Core/           no JUCE, no dependencies, testable on its own
  ArborGraph    growth rule, geometry, prime-snapped delays
  Mesh          forward waveguide DSP + exact adjoint gradient
  BandLoss      octave filterbank, log-envelope objective, dJ/dy
  Fitter        closed-form seed + Adam on the adjoint
Source/         JUCE plugin: processor, editor
Tests/          core_test.cpp — the four checks above
```

The core is deliberately JUCE-free. It compiles standalone with a single g++ line, which is what let the gradient be verified against finite differences before any of this was wrapped in a plugin.

---

*Do not hype. Do not lie. Just show.*
