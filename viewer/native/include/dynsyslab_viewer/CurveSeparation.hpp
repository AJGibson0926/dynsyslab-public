#pragma once
// Curves that do not share a range, shown so that each can be read: two on one plot with an ordinate each, or a plot for every
// region of the plane that curves occupy. The plot settings "y_axes" and "regions" switch both (PlotSettings.hpp).
#include "dynsyslab_viewer/Model.hpp"

#include <vector>

namespace dsl {

// A plot of two curves (or families of one colour each) on one ordinate, as states against time are.
[[nodiscard]] bool canSplitOrdinates(const Figure& figure);
// The first keeps the left ordinate and the second gets one on the right, each over the full height. Axis titles, ticks and
// labels take the curves' colours and there is no legend. False, unchanged, when it cannot be split.
bool splitOrdinates(Figure& figure);
void joinOrdinates(Figure& figure);
// The same for curves chosen by position: those from trace `first` on (guides excepted) get the right ordinate, titled
// `rightLabel`; the rest keep the left, which keeps the figure's y label. Axis ink stays the plot's text colour, for the curves
// differ in line style rather than colour. False, unchanged, when either side has no finite value.
bool putOnRightOrdinate(Figure& figure, std::size_t first, const std::string& rightLabel);

// Whether the curves could lie in several regions; cheap, and not a promise.
[[nodiscard]] bool maySeparateRegions(const Figure& figure);
// One subplot for each region the curves occupy, zoomed to it, at most `most`, from the top left. They share a card, its title
// and one legend (Figure::subplots). Guides (Trace::role "guide") lie in no region and are drawn in all. A single region: the
// figure as it is.
[[nodiscard]] std::vector<Figure> separateRegions(const Figure& figure, std::size_t most = 6);
// Replace figure `index` by its regions, or the subplots it belongs to by the figure they came from; whether anything changed.
bool separateRegions(Payload& payload, std::size_t index);
bool joinRegions(Payload& payload, std::size_t index);

}  // namespace dsl
