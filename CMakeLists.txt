cmake_minimum_required(VERSION 3.22)
project(ArborVerb VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(APPLE)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "10.13" CACHE STRING "" FORCE)
endif()

# Single-config generators (Makefiles, Ninja) get Release by default.
# Multi-config generators (Visual Studio, Xcode) ignore this - pass
# --config Release to the build step instead.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# ---------------------------------------------------------------- JUCE
# Set ARBORVERB_JUCE_PATH to a local JUCE checkout to skip the download.
option(ARBORVERB_BUILD_TESTS "Build the core test executable" ON)
set(ARBORVERB_JUCE_PATH "" CACHE PATH "Path to an existing JUCE checkout")

if(ARBORVERB_JUCE_PATH)
    add_subdirectory(${ARBORVERB_JUCE_PATH} juce_build)
else()
    include(FetchContent)
    FetchContent_Declare(
        JUCE
        GIT_REPOSITORY https://github.com/juce-framework/JUCE.git
        GIT_TAG        8.0.6
        GIT_SHALLOW    TRUE)
    FetchContent_MakeAvailable(JUCE)
endif()

# ---------------------------------------------------------------- core
# Deliberately free of JUCE so it can be unit-tested, reused, or ported.
add_library(arbor_core STATIC
    Core/ArborGraph.cpp
    Core/Mesh.cpp
    Core/BandLoss.cpp
    Core/Fitter.cpp)
target_include_directories(arbor_core PUBLIC Core)
target_compile_features(arbor_core PUBLIC cxx_std_17)

# Guard the optimisation flags by configuration. MSVC's Debug config adds
# /RTC1 (runtime checks), which is incompatible with /O2 - setting it
# unconditionally breaks the Debug build with error D8016.
if(MSVC)
    target_compile_options(arbor_core PRIVATE
        $<$<CONFIG:Release,RelWithDebInfo,MinSizeRel>:/O2 /fp:fast>)
else()
    target_compile_options(arbor_core PRIVATE
        $<$<CONFIG:Release,RelWithDebInfo,MinSizeRel>:-O3 -ffast-math>)
endif()

# ---------------------------------------------------------------- plugin
juce_add_plugin(ArborVerb
    COMPANY_NAME              "PerceptionLab"
    PLUGIN_MANUFACTURER_CODE  Pcln
    PLUGIN_CODE               Arbv
    FORMATS                   VST3 Standalone
    PRODUCT_NAME              "ArborVerb"
    IS_SYNTH                  FALSE
    NEEDS_MIDI_INPUT          FALSE
    NEEDS_MIDI_OUTPUT         FALSE
    COPY_PLUGIN_AFTER_BUILD   TRUE)

target_sources(ArborVerb PRIVATE
    Source/PluginProcessor.cpp
    Source/PluginEditor.cpp)

target_compile_definitions(ArborVerb PUBLIC
    JUCE_WEB_BROWSER=0
    JUCE_USE_CURL=0
    JUCE_VST3_CAN_REPLACE_VST2=0
    JUCE_DISPLAY_SPLASH_SCREEN=0)

target_link_libraries(ArborVerb PRIVATE
    arbor_core
    juce::juce_audio_utils
    juce::juce_dsp
    PUBLIC
    juce::juce_recommended_config_flags
    juce::juce_recommended_lto_flags
    juce::juce_recommended_warning_flags)

# ---------------------------------------------------------------- tests
if(ARBORVERB_BUILD_TESTS)
    add_executable(arbor_core_test Tests/core_test.cpp)
    target_link_libraries(arbor_core_test PRIVATE arbor_core)
    enable_testing()
    add_test(NAME core COMMAND arbor_core_test)
endif()