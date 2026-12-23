#pragma once
// How a periodic orbit is drawn, in the torus and in the section plot alike: sinks are filled circles, saddles open diamonds,
// sources open circles. What the bifurcation diagram draws (the attractors) has the colour its present mode gives it there;
// unstable orbits, which the diagram has no colour for, are coloured by their stability.
#include "TorusSectionData.hpp"

#include <windows.h>
#include <gdiplus.h>

#include <vector>

namespace dsl {

inline Gdiplus::Color selectedColor() { return Gdiplus::Color(255, 195, 35, 50); }    // the selected trajectory's section points
inline Gdiplus::Color otherColor() { return Gdiplus::Color(255, 24, 128, 72); }        // another attractor's, as a stable orbit
inline Gdiplus::Color stableColor() { return Gdiplus::Color(255, 24, 128, 72); }       // a direction that converges
inline Gdiplus::Color unstableColor() { return Gdiplus::Color(255, 196, 38, 52); }     // a direction that diverges

inline Gdiplus::Color orbitColor(const TorusSectionData::Orbit& orbit, BYTE alpha = 255) {
    if (orbit.stability == "sink") return Gdiplus::Color(alpha, 24, 128, 72);
    if (orbit.stability == "saddle") return Gdiplus::Color(alpha, 214, 106, 0);
    if (orbit.stability == "source") return Gdiplus::Color(alpha, 196, 38, 52);
    return Gdiplus::Color(alpha, 110, 70, 160);
}

inline Gdiplus::Color diagramColor(std::uint32_t rgb, BYTE alpha = 255) {
    return Gdiplus::Color(alpha, BYTE(rgb >> 16), BYTE(rgb >> 8), BYTE(rgb));
}
// Of attractor i, or of a stable orbit i, in recorded period k.
inline Gdiplus::Color attractorColor(const TorusSectionData& data, const TorusSectionData::Colours* colours, std::size_t i, std::size_t k) {
    if (colours && i < colours->attractors.size() && !colours->attractors[i].empty())
        return diagramColor(colours->attractors[i][k % colours->attractors[i].size()]);
    return data.attractors[i].selected ? selectedColor() : otherColor();
}
inline Gdiplus::Color orbitColor(const TorusSectionData& data, const TorusSectionData::Colours* colours, std::size_t i, std::size_t k) {
    if (colours && data.orbits[i].attractor && i < colours->orbits.size() && !colours->orbits[i].empty())
        return diagramColor(colours->orbits[i][k % colours->orbits[i].size()]);
    return orbitColor(data.orbits[i]);
}

// Where an orbit bifurcates, in the legend and on the diagram: a flip is an open square, a saddle-node an open triangle, a
// pitchfork an open circle.
inline void drawBifurcationMarker(Gdiplus::Graphics& g, const std::string& kind, float x, float y, float r) {
    Gdiplus::Pen outline(Gdiplus::Color(255, 110, 40, 160), 0.45f * r);
    Gdiplus::SolidBrush halo(Gdiplus::Color(230, 255, 255, 255));
    if (kind == "pitchfork") {
        g.FillEllipse(&halo, x - r, y - r, 2 * r, 2 * r);
        g.DrawEllipse(&outline, x - r, y - r, 2 * r, 2 * r);
        return;
    }
    const Gdiplus::PointF square[]{{x - r, y - r}, {x + r, y - r}, {x + r, y + r}, {x - r, y + r}};
    const Gdiplus::PointF triangle[]{{x, y - 1.15f * r}, {x + 1.1f * r, y + 0.85f * r}, {x - 1.1f * r, y + 0.85f * r}};
    const auto* points = kind == "flip" ? square : triangle;
    const int count = kind == "flip" ? 4 : 3;
    g.FillPolygon(&halo, points, count);
    g.DrawPolygon(&outline, points, count);
}

// A disc in the colours of the points it stands for: one slice for each different colour, eight at most.
inline void drawColorDisc(Gdiplus::Graphics& g, const std::vector<Gdiplus::Color>& colours, float x, float y, float r) {
    for (std::size_t i = 0; i < colours.size(); ++i) {
        Gdiplus::SolidBrush fill(colours[i]);
        if (colours.size() == 1) g.FillEllipse(&fill, x - r, y - r, 2 * r, 2 * r);
        else g.FillPie(&fill, x - r, y - r, 2 * r, 2 * r, -90 + 360.0f * float(i) / float(colours.size()), 360.0f / float(colours.size()));
    }
}

// A marker of the orbit centred on a pixel, radius r.
inline void drawOrbitMarker(Gdiplus::Graphics& g, const TorusSectionData::Orbit& orbit, float x, float y, float r, Gdiplus::Color color) {
    Gdiplus::Pen outline(color, 2.0f);
    Gdiplus::SolidBrush fill(color), halo(Gdiplus::Color(200, 255, 255, 255));
    if (orbit.stability == "saddle") {
        const Gdiplus::PointF diamond[]{{x, y - 1.25f * r}, {x + 1.25f * r, y}, {x, y + 1.25f * r}, {x - 1.25f * r, y}};
        g.FillPolygon(&halo, diamond, 4);
        g.DrawPolygon(&outline, diamond, 4);
    } else if (orbit.stability == "sink") {
        g.FillEllipse(&halo, x - r - 1, y - r - 1, 2 * r + 2, 2 * r + 2);
        g.FillEllipse(&fill, x - r, y - r, 2 * r, 2 * r);
    } else {
        g.FillEllipse(&halo, x - r, y - r, 2 * r, 2 * r);
        g.DrawEllipse(&outline, x - r, y - r, 2 * r, 2 * r);
    }
}

}  // namespace dsl
