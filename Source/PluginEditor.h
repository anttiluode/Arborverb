#pragma once
#include "PluginProcessor.h"

// The body itself, drawn live. Dragging moves the left listening point,
// shift-dragging moves the right one. Because different cells on the same
// body have essentially uncorrelated transfer histories, this is a real
// control over the sound and not a decoration.
class ArborView : public juce::Component
{
public:
    explicit ArborView (ArborVerbProcessor& p) : proc (p) {}
    void paint (juce::Graphics&) override;
    void mouseDown (const juce::MouseEvent&) override;
    void mouseDrag (const juce::MouseEvent&) override;

private:
    void toModel (juce::Point<float> screen, float& mx, float& my) const;
    ArborVerbProcessor& proc;
    float scale = 1.0f, offX = 0.0f, offY = 0.0f;
};

class ArborVerbEditor : public juce::AudioProcessorEditor,
                        private juce::Timer
{
public:
    explicit ArborVerbEditor (ArborVerbProcessor&);
    void paint (juce::Graphics&) override;
    void resized() override;

private:
    void timerCallback() override;
    void addKnob (juce::Slider&, juce::Label&, const juce::String& text, const char* paramId);

    ArborVerbProcessor& proc;
    ArborView view;

    juce::Slider mix, decay, damping, size, loops, cells, ear, drive;
    juce::Label  mixL, decayL, dampingL, sizeL, loopsL, cellsL, earL, driveL;
    std::vector<std::unique_ptr<juce::AudioProcessorValueTreeState::SliderAttachment>> attachments;

    juce::TextButton loadButton { "Load IR" }, fitButton { "Fit" }, growButton { "Grow" };
    juce::Label status;
    std::unique_ptr<juce::FileChooser> chooser;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR (ArborVerbEditor)
};
