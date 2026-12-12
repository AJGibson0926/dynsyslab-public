#pragma once

#include <windows.h>

#include <filesystem>
#include <string>

namespace dsl {

class PlotCanvas;

struct PlotExportResult {
    bool succeeded = false;
    bool cancelled = false;
    std::wstring detail;
};

PlotExportResult copyPlotToClipboard(HWND owner, PlotCanvas& canvas);
PlotExportResult savePlotAsPng(HWND owner, PlotCanvas& canvas,
                               const std::wstring& suggestedStem);
PlotExportResult savePlotToDisk(HWND owner, PlotCanvas& canvas,
                                const std::wstring& suggestedStem);
bool saveBitmapAsPdf(const std::filesystem::path& path,HBITMAP bitmap,
                     int width,int height);

}  // namespace dsl
