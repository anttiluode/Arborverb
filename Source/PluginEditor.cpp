#include "PluginEditor.h"

using namespace juce;

static const Colour kInk     = Colour::fromRGB (10, 22, 26);
static const Colour kInk2    = Colour::fromRGB (16, 34, 40);
static const Colour kBranch  = Colour::fromRGB (108, 150, 158);
static const Colour kAmber   = Colour::fromRGB (232, 168,  76);
static const Colour kCyan    = Colour::fromRGB ( 92, 208, 216);
static const Colour kMagenta = Colour::fromRGB (226, 110, 176);
static const Colour kText    = Colour::fromRGB (176, 202, 206);

// ------------------------------------------------------------------ view

void ArborView::toModel (Point<float> s, float& mx, float& my) const
{
    mx = (s.x - offX) / scale;
    my = (s.y - offY) / scale;
}

void ArborView::paint (Graphics& g)
{
    g.fillAll (kInk);

    const SpinLock::ScopedTryLockType lock (proc.displayLock);
    if (! lock.isLocked()) return;

    const auto& gr = proc.displayGraph;
    if (gr.nodes.empty()) return;

    float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
    for (auto& n : gr.nodes)
    {
        minX = std::min (minX, n.x); maxX = std::max (maxX, n.x);
        minY = std::min (minY, n.y); maxY = std::max (maxY, n.y);
    }
    const float w = std::max (1.0f, maxX - minX), h = std::max (1.0f, maxY - minY);
    const float pad = 26.0f;
    scale = std::min ((getWidth()  - 2 * pad) / w, (getHeight() - 2 * pad) / h);
    offX = pad - minX * scale + ((getWidth()  - 2 * pad) - w * scale) * 0.5f;
    offY = pad - minY * scale + ((getHeight() - 2 * pad) - h * scale) * 0.5f;

    auto px = [&] (int i) { return Point<float> (gr.nodes[(size_t) i].x * scale + offX,
                                                 gr.nodes[(size_t) i].y * scale + offY); };

    // branches, brightness following the wave energy at their endpoints
    const auto& e = proc.displayEnergy;
    for (auto& ed : gr.edges)
    {
        float a = 0.0f;
        if ((size_t) ed.a < e.size() && (size_t) ed.b < e.size())
            a = 0.5f * (e[(size_t) ed.a] + e[(size_t) ed.b]);
        const float lit = std::min (1.0f, a * 9.0f);
        g.setColour (kBranch.withAlpha (0.28f + 0.65f * lit));
        g.drawLine (Line<float> (px (ed.a), px (ed.b)), 0.9f + 1.8f * lit);
    }

    // nodes
    for (size_t i = 0; i < gr.nodes.size(); ++i)
    {
        const float a = (i < e.size()) ? std::min (1.0f, e[i] * 9.0f) : 0.0f;
        if (a > 0.02f)
        {
            g.setColour (kCyan.withAlpha (0.16f * a));
            const auto p = px ((int) i);
            g.fillEllipse (p.x - 7.0f * a, p.y - 7.0f * a, 14.0f * a, 14.0f * a);
        }
    }

    auto marker = [&] (int node, Colour c, const String& label)
    {
        if (node < 0 || (size_t) node >= gr.nodes.size()) return;
        const auto p = px (node);
        g.setColour (c.withAlpha (0.22f));
        g.fillEllipse (p.x - 11.0f, p.y - 11.0f, 22.0f, 22.0f);
        g.setColour (c);
        g.fillEllipse (p.x - 3.5f, p.y - 3.5f, 7.0f, 7.0f);
        g.setFont (Font (Font::getDefaultMonospacedFontName(), 11.0f, Font::plain));
        g.drawText (label, (int) p.x + 12, (int) p.y - 8, 60, 16, Justification::left);
    };

    // input injection sites
    // (they are also the fitted taps' complement, so they are worth seeing)
    marker (proc.displayEarL, kMagenta, "ear L");
    marker (proc.displayEarR, kCyan,    "ear R");

    g.setColour (kText.withAlpha (0.5f));
    g.setFont (Font (Font::getDefaultMonospacedFontName(), 11.0f, Font::plain));
    g.drawText (String (gr.nodes.size()) + " cells   " + String (gr.edges.size()) + " branches",
                8, getHeight() - 20, 260, 16, Justification::left);
    g.drawText ("drag = ear L    shift-drag = ear R",
                getWidth() - 268, getHeight() - 20, 260, 16, Justification::right);
}

void ArborView::mouseDown (const MouseEvent& ev) { mouseDrag (ev); }

void ArborView::mouseDrag (const MouseEvent& ev)
{
    float mx = 0, my = 0;
    toModel (ev.position, mx, my);
    const int node = proc.pickNearestNode (mx, my);

    const SpinLock::ScopedTryLockType lock (proc.displayLock);
    if (! lock.isLocked()) return;
    if (ev.mods.isShiftDown()) proc.displayEarR = node;
    else                       proc.displayEarL = node;
}

// ---------------------------------------------------------------- editor

ArborVerbEditor::ArborVerbEditor (ArborVerbProcessor& p)
    : AudioProcessorEditor (&p), proc (p), view (p)
{
    addAndMakeVisible (view);

    addKnob (mix,     mixL,     "MIX",     "mix");
    addKnob (decay,   decayL,   "DECAY",   "decay");
    addKnob (damping, dampingL, "DAMPING", "damping");
    addKnob (size,    sizeL,    "SIZE",    "size");
    addKnob (loops,   loopsL,   "LOOPS",   "loops");
    addKnob (cells,   cellsL,   "CELLS",   "cells");
    addKnob (ear,     earL,     "EAR",     "ear");
    addKnob (drive,   driveL,   "DRIVE",   "drive");

    for (auto* b : { &loadButton, &fitButton, &growButton })
    {
        addAndMakeVisible (b);
        b->setColour (TextButton::buttonColourId, kInk2);
        b->setColour (TextButton::textColourOffId, kText);
    }

    loadButton.onClick = [this]
    {
        chooser = std::make_unique<FileChooser> ("Choose an impulse response",
                                                 File::getSpecialLocation (File::userHomeDirectory),
                                                 "*.wav;*.aiff;*.aif;*.flac");
        chooser->launchAsync (FileBrowserComponent::openMode | FileBrowserComponent::canSelectFiles,
                              [this] (const FileChooser& fc)
                              {
                                  const auto f = fc.getResult();
                                  if (f.existsAsFile()) proc.loadImpulseResponse (f);
                              });
    };

    fitButton.onClick  = [this] { if (proc.isFitting()) proc.cancelFit(); else proc.startFit(); };
    growButton.onClick = [this] { proc.regrow (Random::getSystemRandom().nextInt ({ 1, 100000 })); };

    addAndMakeVisible (status);
    status.setColour (Label::textColourId, kText.withAlpha (0.8f));
    status.setFont (Font (Font::getDefaultMonospacedFontName(), 12.0f, Font::plain));

    setResizable (true, true);
    setResizeLimits (720, 460, 1800, 1200);
    setSize (900, 600);
    startTimerHz (30);
}

void ArborVerbEditor::addKnob (Slider& s, Label& l, const String& text, const char* paramId)
{
    addAndMakeVisible (s);
    s.setSliderStyle (Slider::RotaryHorizontalVerticalDrag);
    s.setTextBoxStyle (Slider::TextBoxBelow, false, 62, 15);
    s.setColour (Slider::rotarySliderFillColourId, kCyan);
    s.setColour (Slider::rotarySliderOutlineColourId, kInk2);
    s.setColour (Slider::thumbColourId, kAmber);
    s.setColour (Slider::textBoxTextColourId, kText);
    s.setColour (Slider::textBoxOutlineColourId, Colours::transparentBlack);

    addAndMakeVisible (l);
    l.setText (text, dontSendNotification);
    l.setJustificationType (Justification::centred);
    l.setColour (Label::textColourId, kText.withAlpha (0.65f));
    l.setFont (Font (Font::getDefaultMonospacedFontName(), 10.0f, Font::plain));

    attachments.push_back (std::make_unique<AudioProcessorValueTreeState::SliderAttachment>
                           (proc.apvts, paramId, s));
}

void ArborVerbEditor::paint (Graphics& g)
{
    g.fillAll (kInk);
    g.setColour (kInk2);
    g.fillRect (0, getHeight() - 152, getWidth(), 152);

    g.setColour (kText);
    g.setFont (Font (Font::getDefaultMonospacedFontName(), 15.0f, Font::bold));
    g.drawText ("ARBORVERB", 14, 10, 300, 20, Justification::left);
    g.setColour (kText.withAlpha (0.45f));
    g.setFont (Font (Font::getDefaultMonospacedFontName(), 11.0f, Font::plain));
    g.drawText ("a grown waveguide mesh that fits itself to a room",
                14, 28, 460, 16, Justification::left);

    if (proc.isFitting())
    {
        const float pr = proc.fitProgress();
        auto r = Rectangle<int> (getWidth() - 240, 14, 220, 8).toFloat();
        g.setColour (kInk2);
        g.fillRoundedRectangle (r, 4.0f);
        g.setColour (kAmber);
        g.fillRoundedRectangle (r.withWidth (r.getWidth() * pr), 4.0f);
        g.setColour (kText.withAlpha (0.7f));
        g.setFont (Font (Font::getDefaultMonospacedFontName(), 11.0f, Font::plain));
        g.drawText ("fitting  loss " + String (proc.fitLoss(), 4)
                    + "  (from " + String (proc.fitInitialLoss(), 4) + ")",
                    getWidth() - 380, 26, 360, 16, Justification::right);
    }
}

void ArborVerbEditor::resized()
{
    auto r = getLocalBounds();
    auto bottom = r.removeFromBottom (152);
    r.removeFromTop (48);
    view.setBounds (r.reduced (10, 4));

    auto row = bottom.removeFromTop (34).reduced (12, 4);
    loadButton.setBounds (row.removeFromLeft (100));
    row.removeFromLeft (8);
    fitButton.setBounds (row.removeFromLeft (100));
    row.removeFromLeft (8);
    growButton.setBounds (row.removeFromLeft (100));
    row.removeFromLeft (14);
    status.setBounds (row);

    Slider* knobs[] = { &mix, &decay, &damping, &size, &loops, &cells, &ear, &drive };
    Label*  labels[] = { &mixL, &decayL, &dampingL, &sizeL, &loopsL, &cellsL, &earL, &driveL };
    const int count = 8;
    const int w = bottom.getWidth() / count;

    for (int i = 0; i < count; ++i)
    {
        auto cell = bottom.removeFromLeft (w).reduced (4, 2);
        labels[i]->setBounds (cell.removeFromTop (13));
        knobs[i]->setBounds (cell);
    }
}

void ArborVerbEditor::timerCallback()
{
    view.repaint();
    fitButton.setButtonText (proc.isFitting() ? "Cancel" : "Fit");
    const auto s = proc.statusText();
    if (status.getText() != s) status.setText (s, dontSendNotification);
    if (proc.isFitting()) repaint (getWidth() - 400, 0, 400, 48);
}
