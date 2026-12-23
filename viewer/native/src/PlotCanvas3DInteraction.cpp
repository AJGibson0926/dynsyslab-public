#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "Plot3DDrawing.hpp"

namespace dsl {
bool PlotCanvas::key3D(WPARAM key, unsigned modifiers) {
    if (!payload_) return false;
    std::optional<std::size_t> index = active3DFigure_;
    if (!index || *index >= payload_->figures.size()
        || payload_->figures[*index].kind != "three_d") {
        for (const auto& hit : hitRegions_)
            if (hit.figureIndex < payload_->figures.size()
                && payload_->figures[hit.figureIndex].kind == "three_d") {
                index = hit.figureIndex; break;
            }
    }
    if (!index) return false;
    Plot3DCamera camera(cameras3D_[cameraSlot(*index)]);
    bool handled = true;
    const bool control = (modifiers & gesture::kControl) != 0;
    const bool alt = (modifiers & gesture::kAlt) != 0;
    const bool fine = (modifiers & gesture::kShift) != 0;
    const double step = fine ? 7.0 : 22.0;
    if (key == VK_HOME || key == L'0' || key == VK_NUMPAD0)
        camera.setState(Plot3DCameraState::initialFor(payload_->figures[*index]));
    else if (key == L'P') camera.toggleProjection();
    else if (key == VK_ADD || key == VK_OEM_PLUS) camera.zoomBy(fine ? 1.06 : 1.18);
    else if (key == VK_SUBTRACT || key == VK_OEM_MINUS) camera.zoomBy(fine ? 1.0 / 1.06 : 1.0 / 1.18);
    else if (alt && (key == VK_UP || key == VK_RIGHT)) camera.zoomBy(fine ? 1.06 : 1.18);
    else if (alt && (key == VK_DOWN || key == VK_LEFT)) camera.zoomBy(fine ? 1.0 / 1.06 : 1.0 / 1.18);
    else if (control && key == VK_LEFT) camera.apply(Plot3DControl::pan_left);
    else if (control && key == VK_RIGHT) camera.apply(Plot3DControl::pan_right);
    else if (control && key == VK_UP) camera.apply(Plot3DControl::pan_up);
    else if (control && key == VK_DOWN) camera.apply(Plot3DControl::pan_down);
    else if (key == VK_LEFT) camera.orbit(-step, 0.0);
    else if (key == VK_RIGHT) camera.orbit(step, 0.0);
    else if (key == VK_UP) camera.orbit(0.0, -step);
    else if (key == VK_DOWN) camera.orbit(0.0, step);
    else handled = false;
    if (!handled) return false;
    cameras3D_[cameraSlot(*index)] = camera.state(); active3DFigure_ = index;
    rasterCache_.reset(); InvalidateRect(window_, nullptr, FALSE); return true;
}

// A drag of the torus' section plane: the plane turns about the vertical axis to the drive angle under the pointer, and the
// section plot (the observer) follows at every step.
void PlotCanvas::turnTorusSection(POINT point) {
    if (!payload_ || draggedFigure_ >= payload_->figures.size() || !payload_->figures[draggedFigure_].trajectoryTorus) return;
    auto& figure = payload_->figures[draggedFigure_];
    const Plot3DViewport viewport{dragStartTransform_.left, dragStartTransform_.top, dragStartTransform_.width, dragStartTransform_.height};
    const Plot3DCamera camera(cameras3D_[cameraSlot(draggedFigure_)]);
    const double angle = torusAngleAt(figure, camera, viewport, point.x, point.y);
    figure.trajectoryTorus->sectionPhase = angle;
    rasterCache_.reset();
    InvalidateRect(window_, nullptr, FALSE);
    if (torusSectionObserver_) torusSectionObserver_(angle);
    gesture::show(gesture::Pointer::turn);
}

}  // namespace dsl
