#pragma once

#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <string>

namespace dsl {

// The Fourier views of a trajectory archive:
//   fourier, control_fourier           amplitude spectra of every state or input
//   spectrogram, control_spectrogram   their windowed Fourier transforms over time
//   time_frequency                     one state: a page per window position, with the series (window shaded), the
//                                      spectrogram (window marked) and that window's spectrum
bool isFourierView(const std::string& view);
Payload buildFourierPayload(const std::filesystem::path& source, const std::string& view,
                            const dynsyslab::core::NpzRecord& archive,
                            const dynsyslab::core::json::Value& metadata, const FourierView& settings = {});

}  // namespace dsl
