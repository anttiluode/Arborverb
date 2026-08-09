#include "PluginProcessor.h"
#include "PluginEditor.h"
#include <juce_audio_formats/juce_audio_formats.h>

using namespace juce;

static float getParam (AudioProcessorValueTreeState& s, const char* id)
{
    if (auto* p = s.getRawParameterValue (id)) return p->load();
    return 0.0f;
}

AudioProcessorValueTreeState::ParameterLayout ArborVerbProcessor::makeLayout()
{
    using P = AudioParameterFloat;
    std::vector<std::unique_ptr<RangedAudioParameter>> v;

    v.push_back (std::make_unique<P> (ParameterID { "mix", 1 }, "Mix",
                                      NormalisableRange<float> (0.0f, 1.0f), 0.35f));
    v.push_back (std::make_unique<P> (ParameterID { "decay", 1 }, "Decay",
                                      NormalisableRange<float> (0.15f, 12.0f, 0.0f, 0.4f), 2.2f));
    v.push_back (std::make_unique<P> (ParameterID { "damping", 1 }, "Damping",
                                      NormalisableRange<float> (0.05f, 1.0f), 0.42f));
    v.push_back (std::make_unique<P> (ParameterID { "size", 1 }, "Size",
                                      NormalisableRange<float> (0.35f, 2.6f), 1.0f));
    v.push_back (std::make_unique<P> (ParameterID { "loops", 1 }, "Loops",
                                      NormalisableRange<float> (0.0f, 1.0f), 0.45f));
    v.push_back (std::make_unique<P> (ParameterID { "cells", 1 }, "Cells",
                                      NormalisableRange<float> (24.0f, 320.0f, 1.0f), 120.0f));
    v.push_back (std::make_unique<P> (ParameterID { "ear", 1 }, "Ear",
                                      NormalisableRange<float> (0.0f, 1.0f), 0.35f));
    v.push_back (std::make_unique<P> (ParameterID { "drive", 1 }, "Drive",
                                      NormalisableRange<float> (0.05f, 4.0f), 1.0f));
    return { v.begin(), v.end() };
}

ArborVerbProcessor::ArborVerbProcessor()
    : AudioProcessor (BusesProperties()
                          .withInput  ("Input",  AudioChannelSet::stereo(), true)
                          .withOutput ("Output", AudioChannelSet::stereo(), true)),
      Thread ("ArborVerb worker"),
      apvts (*this, nullptr, "ARBORVERB", makeLayout())
{
    mesh[0] = std::make_unique<arbor::Mesh>();
    mesh[1] = std::make_unique<arbor::Mesh>();
    startThread (Thread::Priority::low);
}

ArborVerbProcessor::~ArborVerbProcessor()
{
    abortFit = true;
    signalThreadShouldExit();
    notify();
    stopThread (3000);
}

bool ArborVerbProcessor::isBusesLayoutSupported (const BusesLayout& layouts) const
{
    const auto& out = layouts.getMainOutputChannelSet();
    if (out != AudioChannelSet::mono() && out != AudioChannelSet::stereo()) return false;
    return layouts.getMainInputChannelSet() == out;
}

void ArborVerbProcessor::setStatus (const String& s)
{
    const SpinLock::ScopedLockType l (statusLock);
    status = s;
}

String ArborVerbProcessor::statusText() const
{
    const SpinLock::ScopedLockType l (const_cast<SpinLock&> (statusLock));
    return status;
}

void ArborVerbProcessor::prepareToPlay (double sampleRate, int samplesPerBlock)
{
    sr = sampleRate;
    wet.setSize (2, samplesPerBlock, false, false, true);
    ready = false;
    rebuildWanted = true;
    notify();
}

// ------------------------------------------------------------ worker thread
void ArborVerbProcessor::rebuildGraphAndMesh()
{
    state.seed  = state.seed;
    state.cells = (int) getParam (apvts, "cells");
    state.loops = getParam (apvts, "loops");
    state.size  = getParam (apvts, "size");

    arbor::ArborGraph g;
    g.grow (state.cells, state.loops, state.size * 1.35f, (uint32_t) state.seed);

    const int inactive = 1 - active.load();
    mesh[(size_t) inactive]->build (g, sr, 4, 4);
    mesh[(size_t) inactive]->setDecay (state.t60Low, state.t60High);

    // Carry a previous fit across a size change, but not across a topology
    // change - the gains belong to specific edges.
    if (state.fitted && (int) state.params.edgeGain.size() == mesh[(size_t) inactive]->numEdges())
    {
        mesh[(size_t) inactive]->setParams (state.params);
    }
    else
    {
        state.fitted = false;
        mesh[(size_t) inactive]->setParams (mesh[(size_t) inactive]->defaultParams());
    }

    graph = g;
    active.store (inactive);
    ready = true;
    publishDisplay();
    Thread::sleep (60);   // let any block still touching the other slot finish
}

void ArborVerbProcessor::publishDisplay()
{
    const SpinLock::ScopedLockType l (displayLock);
    displayGraph = graph;
    auto& m = *mesh[(size_t) active.load()];
    displayEnergy.assign ((size_t) m.numNodes(), 0.0f);
    displayEarL = m.outputNodes().empty() ? 0 : m.outputNodes().front();
    displayEarR = m.outputNodes().empty() ? 0 : m.outputNodes().back();
}

void ArborVerbProcessor::run()
{
    while (! threadShouldExit())
    {
        if (rebuildWanted.exchange (false))
        {
            setStatus ("Growing...");
            rebuildGraphAndMesh();
            setStatus (state.fitted ? "Fit retained." : "Grown. Load an impulse response to fit.");
        }

        if (fitWanted.exchange (false))
        {
            std::vector<float> tgt;
            {
                const SpinLock::ScopedLockType l (targetLock);
                tgt = targetIR;
            }

            if (tgt.size() < 512)
            {
                setStatus ("Load an impulse response first.");
            }
            else if (ready.load())
            {
                fitting = true;
                abortFit = false;
                progress = 0.0f;

                // Fit a private copy so the audio thread keeps playing the
                // current reverb throughout. Only the resulting scalars are
                // handed over, and only when the fit finishes.
                arbor::Mesh work;
                work.build (graph, sr, 4, 4);

                arbor::FitOptions opt;
                opt.iterations = 120;
                opt.learningRate = 0.03f;
                opt.maxFitSamples = (int) std::min<size_t> (tgt.size(), (size_t) (sr * 0.5));

                arbor::Fitter fitter;
                auto rep = fitter.fit (work, tgt, sr, opt,
                    [this, &opt] (int it, float l)
                    {
                        progress = (float) it / (float) opt.iterations;
                        currentLoss = l;
                        if (it == 1) initialLoss = l;
                        return ! abortFit.load() && ! threadShouldExit();
                    });

                if (! abortFit.load())
                {
                    state.params = work.getParams();
                    state.t60Low = rep.t60Low;
                    state.t60High = rep.t60High;
                    state.fitted = true;
                    state.sourceName = targetName;
                    {
                        const SpinLock::ScopedLockType l (paramLock);
                        pendingParams = state.params;
                        paramsPending = true;
                    }

                    setStatus (String ("Fitted ") + targetName + "  -  loss "
                               + String (rep.initialLoss, 3) + " -> " + String (rep.finalLoss, 3)
                               + "   T60 " + String (rep.t60Low, 2) + " s / "
                               + String (rep.t60High, 2) + " s HF");
                }
                else
                {
                    setStatus ("Fit cancelled.");
                }

                fitting = false;
                progress = 0.0f;
            }
        }
        wait (40);
    }
}

// ------------------------------------------------------------ audio thread
void ArborVerbProcessor::processBlock (AudioBuffer<float>& buffer, MidiBuffer&)
{
    ScopedNoDenormals noDenormals;
    const int n = buffer.getNumSamples();
    const int numCh = buffer.getNumChannels();

    for (int ch = getTotalNumInputChannels(); ch < getTotalNumOutputChannels(); ++ch)
        buffer.clear (ch, 0, n);

    if (! ready.load()) return;

    auto& m = *mesh[(size_t) active.load()];

    // Decay is a closed-form redesign, O(edges) and allocation-free, so it is
    // safe and cheap to apply right here whenever the user moves the knob.
    const float decay   = getParam (apvts, "decay");
    const float damping = getParam (apvts, "damping");

    if (! state.fitted)
        m.setDecay (decay, decay * damping);
    else
        m.setDecay (state.t60Low * (decay / 2.2f), state.t60Low * (decay / 2.2f) * damping);

    if (paramsPending.load())
    {
        const SpinLock::ScopedTryLockType l (paramLock);
        if (l.isLocked())
        {
            m.setParams (pendingParams);
            paramsPending = false;
        }
    }

    {
        const SpinLock::ScopedTryLockType l (displayLock);
        if (l.isLocked()) m.setEars (displayEarL, displayEarR, getParam (apvts, "ear"));
    }

    wet.setSize (2, n, false, false, true);

    const float* inL = buffer.getReadPointer (0);
    const float* inR = buffer.getReadPointer (numCh > 1 ? 1 : 0);
    const float drive = getParam (apvts, "drive");

    AudioBuffer<float> driven (2, n);
    for (int i = 0; i < n; ++i)
    {
        driven.setSample (0, i, inL[i] * drive);
        driven.setSample (1, i, inR[i] * drive);
    }

    m.processStereo (driven.getReadPointer (0), driven.getReadPointer (1),
                     wet.getWritePointer (0), wet.getWritePointer (1), n);

    const float mix = getParam (apvts, "mix");
    for (int ch = 0; ch < numCh; ++ch)
    {
        float* out = buffer.getWritePointer (ch);
        const float* w = wet.getReadPointer (ch < 2 ? ch : 1);
        for (int i = 0; i < n; ++i)
            out[i] = out[i] * (1.0f - mix) + w[i] * mix;
    }

    // Hand the display its energy field; try-lock only, never block audio.
    const SpinLock::ScopedTryLockType l (displayLock);
    if (l.isLocked())
    {
        const auto& e = m.nodeEnergy();
        displayEnergy.assign (e.begin(), e.end());
    }
}

// ------------------------------------------------------------ editor calls
void ArborVerbProcessor::loadImpulseResponse (const File& file)
{
    AudioFormatManager fm;
    fm.registerBasicFormats();

    std::unique_ptr<AudioFormatReader> reader (fm.createReaderFor (file));
    if (reader == nullptr) { setStatus ("Could not read " + file.getFileName()); return; }

    const int len = (int) std::min<int64> (reader->lengthInSamples, (int64) (reader->sampleRate * 8.0));
    AudioBuffer<float> buf ((int) reader->numChannels, len);
    reader->read (&buf, 0, len, 0, true, true);

    // Sum to mono, resample by naive linear interpolation if needed, normalise.
    std::vector<float> mono ((size_t) len, 0.0f);
    for (int c = 0; c < buf.getNumChannels(); ++c)
    {
        const float* p = buf.getReadPointer (c);
        for (int i = 0; i < len; ++i) mono[(size_t) i] += p[i];
    }

    const float invCh = 1.0f / (float) std::max (1, buf.getNumChannels());
    for (auto& v : mono) v *= invCh;

    std::vector<float> resampled;
    if (std::abs (reader->sampleRate - sr) > 1.0)
    {
        const double ratio = sr / reader->sampleRate;
        const int outLen = (int) (len * ratio);
        resampled.resize ((size_t) outLen);
        for (int i = 0; i < outLen; ++i)
        {
            const double srcPos = i / ratio;
            const int i0 = (int) srcPos;
            const int i1 = std::min (len - 1, i0 + 1);
            const float f = (float) (srcPos - i0);
            resampled[(size_t) i] = mono[(size_t) i0] * (1.0f - f) + mono[(size_t) i1] * f;
        }
    }
    else resampled = std::move (mono);

    float peak = 0.0f;
    for (float v : resampled) peak = std::max (peak, std::abs (v));
    if (peak > 1e-9f) for (auto& v : resampled) v /= peak;

    {
        const SpinLock::ScopedLockType l (targetLock);
        targetIR = std::move (resampled);
    }
    targetName = file.getFileName();
    setStatus ("Loaded " + targetName + " (" + String (targetIR.size() / sr, 2) + " s). Press Fit.");
}

void ArborVerbProcessor::startFit()  { fitWanted = true; notify(); }
void ArborVerbProcessor::cancelFit() { abortFit = true; }

void ArborVerbProcessor::regrow (int newSeed)
{
    state.seed = newSeed;
    state.fitted = false;
    rebuildWanted = true;
    notify();
}

void ArborVerbProcessor::setEarNodes (int l, int r)
{
    const SpinLock::ScopedLockType lock (displayLock);
    displayEarL = l;
    displayEarR = r;
}

int ArborVerbProcessor::pickNearestNode (float x, float y) const
{
    const SpinLock::ScopedLockType l (const_cast<SpinLock&> (displayLock));
    int best = 0; float bd = 1e30f;
    for (size_t i = 0; i < displayGraph.nodes.size(); ++i)
    {
        const float dx = displayGraph.nodes[i].x - x, dy = displayGraph.nodes[i].y - y;
        const float d = dx * dx + dy * dy;
        if (d < bd) { bd = d; best = (int) i; }
    }
    return best;
}

AudioProcessorEditor* ArborVerbProcessor::createEditor() { return new ArborVerbEditor (*this); }

// ------------------------------------------------------------ state
void ArborVerbProcessor::getStateInformation (MemoryBlock& dest)
{
    auto tree = apvts.copyState();
    auto xml = std::unique_ptr<XmlElement> (tree.createXml());
    auto* body = xml->createNewChildElement ("ARBOR");

    body->setAttribute ("seed",  state.seed);
    body->setAttribute ("cells", state.cells);
    body->setAttribute ("loops", state.loops);
    body->setAttribute ("size",  state.size);
    body->setAttribute ("t60Low",  state.t60Low);
    body->setAttribute ("t60High", state.t60High);
    body->setAttribute ("fitted", state.fitted);
    body->setAttribute ("source", state.sourceName);

    if (state.fitted)
    {
        MemoryBlock mb;
        auto push = [&mb] (const std::vector<float>& v)
        {
            const int n = (int) v.size();
            mb.append (&n, sizeof (int));
            if (n > 0) mb.append (v.data(), sizeof (float) * (size_t) n);
        };
        push (state.params.edgeGain);
        push (state.params.inWeight);
        push (state.params.outWeight);
        body->setAttribute ("gains", mb.toBase64Encoding());
    }
    copyXmlToBinary (*xml, dest);
}

void ArborVerbProcessor::setStateInformation (const void* data, int size)
{
    auto xml = getXmlFromBinary (data, size);
    if (xml == nullptr) return;

    apvts.replaceState (ValueTree::fromXml (*xml));
    if (auto* body = xml->getChildByName ("ARBOR"))
    {
        state.seed  = body->getIntAttribute ("seed", 3);
        state.cells = body->getIntAttribute ("cells", 120);
        state.loops = (float) body->getDoubleAttribute ("loops", 0.45);
        state.size  = (float) body->getDoubleAttribute ("size", 1.0);
        state.t60Low  = (float) body->getDoubleAttribute ("t60Low", 2.0);
        state.t60High = (float) body->getDoubleAttribute ("t60High", 0.8);
        state.fitted  = body->getBoolAttribute ("fitted", false);
        state.sourceName = body->getStringAttribute ("source");

        if (state.fitted)
        {
            MemoryBlock mb;
            mb.fromBase64Encoding (body->getStringAttribute ("gains"));
            size_t off = 0;
            auto pull = [&mb, &off] (std::vector<float>& v)
            {
                if (off + sizeof (int) > mb.getSize()) return;
                int n = 0;
                mb.copyTo (&n, (int) off, sizeof (int)); off += sizeof (int);
                v.assign ((size_t) std::max (0, n), 0.0f);
                if (n > 0 && off + sizeof (float) * (size_t) n <= mb.getSize())
                {
                    mb.copyTo (v.data(), (int) off, sizeof (float) * (size_t) n);
                    off += sizeof (float) * (size_t) n;
                }
            };
            pull (state.params.edgeGain);
            pull (state.params.inWeight);
            pull (state.params.outWeight);
        }
    }
    rebuildWanted = true;
    notify();
}

juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new ArborVerbProcessor(); }