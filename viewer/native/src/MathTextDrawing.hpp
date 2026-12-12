#pragma once
#include "dynsyslab_viewer/Theme.hpp"
#include <gdiplus.h>
namespace dsl {
float scientificTextScale(HFONT);
Gdiplus::SizeF measureMathText(Gdiplus::Graphics&,const std::wstring&,HFONT);
void drawMathText(Gdiplus::Graphics&,const std::wstring&,const Gdiplus::RectF&,
    HFONT,COLORREF,Gdiplus::StringAlignment=Gdiplus::StringAlignmentNear);
// The same at an explicit size in pixels (the HFONT forms never go below 14 px).
Gdiplus::SizeF measureMathTextPixels(Gdiplus::Graphics&,const std::wstring&,float pixels);
void drawMathTextPixels(Gdiplus::Graphics&,const std::wstring&,const Gdiplus::RectF&,
    float pixels,COLORREF,Gdiplus::StringAlignment=Gdiplus::StringAlignmentNear);
}
