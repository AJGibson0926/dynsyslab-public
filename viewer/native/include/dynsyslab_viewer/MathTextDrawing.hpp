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
// A TeX formula within a line of text: its width, and its height over and under the baseline.
struct MathTextExtent { float width{}, above{}, below{}; };
MathTextExtent measureInlineMath(Gdiplus::Graphics&,const std::wstring& tex,float pixels);
void drawInlineMath(Gdiplus::Graphics&,const std::wstring& tex,float x,float baseline,float pixels,COLORREF);
// On a GDI surface, for controls: one line, centred vertically. Returns or measures its width.
int mathTextWidth(HDC,const std::wstring&,HFONT);
int drawMathText(HDC,const std::wstring&,const RECT&,HFONT,COLORREF,Gdiplus::StringAlignment=Gdiplus::StringAlignmentNear);
// Display equations, one per line of the source, aligned at their first "=" and centred together; a line that starts with
// \text is centred on its own. Returns the size they take at `pixels`.
Gdiplus::SizeF measureDisplayMath(Gdiplus::Graphics&,const std::wstring& lines,float pixels);
// Drawn no larger than `pixels`, and smaller when the area asks for it.
void drawDisplayMath(Gdiplus::Graphics&,const std::wstring& lines,const Gdiplus::RectF&,float pixels,COLORREF);
}
