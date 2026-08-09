#pragma once
#include <juce_audio_processors/juce_audio_processors.h>
#include <juce_dsp/juce_dsp.h>
#include "../Core/ArborGraph.h"
#include "../Core/Mesh.h"
#include "../Core/Fitter.h"

// Snapshot of everything needed to reproduce a fitted reverb exactly.
// Because growth is seeded and deterministic, the topology does not have to
// be stored - only the five numbers that generate it, plus the fitted gains.
// A preset is about a kilobyte. A convolution preset is a megabyte or two.
struct ArborState {
    int   seed  = 3;
    int   cells = 120;
    float loops = 0.45f;
    float size  = 1.0f;
    float t60Low = 2.0f, t60High = 0.8f;
    arbor::MeshParams params;
    bool  fitted = false;
    juce::String sourceName;
};

class ArborVerbProcessor : public juce::AudioProcessor,
                           private juce::Thread
{
public:
    ArborVerbProcessor();
    ~ArborVerbProcessor() override;

    void prepareToPlay (double sampleRate, int samplesPerBlock) override;
    void releaseResources() override {}
    bool isBusesLayoutSupported (const BusesLayout&) const override;
    void processBlock (juce::AudioBuffer<float>&, juce::MidiBuffer&) override;

    juce::AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }

    const juce::String getName() const override { return "ArborVerb"; }
    bool acceptsMidi()  const override { return false; }
    bool producesMidi() const override { return false; }
    bool isMidiEffect() const override { return false; }
    double getTailLengthSeconds() const override { return 12.0; }

    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram (int) override {}
    const juce::String getProgramName (int) override { return {}; }
    void changeProgramName (int, const juce::String&) override {}

    void getStateInformation (juce::MemoryBlock&) override;
    void setStateInformation (const void*, int) override;

    // ---- editor-facing --------------------------------------------------
    juce::AudioProcessorValueTreeState apvts;

    void loadImpulseResponse (const juce::File& file);
    void startFit();
    void cancelFit();
    void regrow (int newSeed);

    bool  isFitting()      const { return fitting.load(); }
    float fitProgress()    const { return progress.load(); }
    float fitLoss()        const { return currentLoss.load(); }
    float fitInitialLoss() const { return initialLoss.load(); }
    juce::String statusText() const;

    // The editor reads these under displayLock.
    juce::SpinLock displayLock;
    arbor::ArborGraph displayGraph;
    std::vector<float> displayEnergy;
    int displayEarL = 0, displayEarR = 0;

    void setEarNodes (int l, int r);
    int  pickNearestNode (float x, float y) const;

    static juce::AudioProcessorValueTreeState::ParameterLayout makeLayout();

private:
    void run() override;                 // background worker: rebuild + fit
    void rebuildGraphAndMesh();
    void publishDisplay();

    double sr = 48000.0;

    // Two meshes; the audio thread reads whichever `active` points at.
    std::unique_ptr<arbor::Mesh> mesh[2];
    arbor::ArborGraph graph;
    std::atomic<int>  active { 0 };
    std::atomic<bool> ready  { false };

    // Parameter handover from the fit thread to the audio thread.
    juce::SpinLock paramLock;
    arbor::MeshParams pendingParams;
    std::atomic<bool> paramsPending { false };

    std::atomic<bool> decayDirty  { true };
    std::atomic<bool> rebuildWanted { false };
    std::atomic<bool> fitWanted   { false };
    std::atomic<bool> fitting     { false };
    std::atomic<bool> abortFit    { false };
    std::atomic<float> progress   { 0.0f };
    std::atomic<float> currentLoss { 0.0f };
    std::atomic<float> initialLoss { 0.0f };

    std::vector<float> targetIR;
    juce::SpinLock targetLock;
    juce::String targetName, status { "No impulse response loaded." };
    juce::SpinLock statusLock;

    ArborState state;
    juce::AudioBuffer<float> wet;

    void setStatus (const juce::String& s);

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (ArborVerbProcessor)
};
