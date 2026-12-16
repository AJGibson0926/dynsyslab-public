#pragma once
// A nonreal eigenvalue is selected with its conjugate: a K-ROM of real quantities needs both members of a pair. The partner
// is the selectable point of the same archive at the mirror image across the real axis (the same in both planes).
#include "dynsyslab_viewer/Model.hpp"

#include <cstddef>
#include <optional>
#include <vector>

namespace dsl {

// The selection id of `id`'s conjugate partner; none for a real eigenvalue or one whose partner is not drawn.
std::optional<std::size_t> conjugateChoice(const Payload& payload, std::size_t id);
// `modes`, sorted and without repeats, with the missing partners added.
std::vector<std::size_t> withConjugateChoices(const Payload& payload, std::vector<std::size_t> modes);
// Whether the point lies below the real axis and its partner is in `selection`: that partner's eigenfunction stands for both.
bool shownByConjugate(const Payload& payload, std::size_t id, const std::vector<std::size_t>& selection);

}  // namespace dsl
