#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include <algorithm>
#include <cmath>
namespace dsl {
namespace {
struct Glyph { std::wstring text; float x{},y{},size{}; bool italic=false; };
struct Rule { float x{},y{},width{}; };
struct Dot { float x{},y{},radius{}; };
// A delimiter stretched over [y, y + height], or a radical sign with its rule.
struct Stretched { wchar_t shape{}; float x{},y{},width{},height{},size{}; };
struct Box {
    float width{},above{},below{};
    std::vector<Glyph> glyphs; std::vector<Rule> rules; std::vector<Dot> dots; std::vector<Stretched> stretched;
    void append(const Box& child,float x,float y) {
        const auto add=[&](const auto& from,auto& to) { for(auto item:from) { item.x+=x;item.y+=y;to.push_back(item); } };
        add(child.glyphs,glyphs);add(child.rules,rules);add(child.dots,dots);add(child.stretched,stretched);
        above=std::max(above,child.above-y);below=std::max(below,child.below+y);
    }
};
// Variables use Cambria's true italic, everything else Cambria Math; the two share a baseline (their ascents, in em).
constexpr float uprightAscent=.778f,italicAscent=.950f;
Gdiplus::Font mathFont(float size,bool italic) {
    return Gdiplus::Font(italic?L"Cambria":L"Cambria Math",size,italic?Gdiplus::FontStyleItalic:Gdiplus::FontStyleRegular,Gdiplus::UnitPixel);
}
Gdiplus::RectF ink(const std::wstring& text,float size,bool italic) {
    Gdiplus::GraphicsPath path; Gdiplus::FontFamily family(italic?L"Cambria":L"Cambria Math"); Gdiplus::RectF bounds;
    path.AddString(text.c_str(),-1,&family,italic?Gdiplus::FontStyleItalic:Gdiplus::FontStyleRegular,size,
        Gdiplus::PointF{},Gdiplus::StringFormat::GenericTypographic());
    path.GetBounds(&bounds);
    return bounds;
}
Box textBox(Gdiplus::Graphics& g,const std::wstring& text,float size,bool italic) {
    Box box;
    const auto font=mathFont(size,italic);
    Gdiplus::RectF bounds;
    Gdiplus::StringFormat format(Gdiplus::StringFormat::GenericTypographic());
    format.SetFormatFlags(format.GetFormatFlags()|Gdiplus::StringFormatFlagsMeasureTrailingSpaces);
    g.MeasureString(text.c_str(),-1,&font,Gdiplus::PointF{},&format,&bounds);
    box.width=bounds.Width;box.above=size*.82f;box.below=size*.27f;
    const float baseline=-box.above+uprightAscent*size;
    box.glyphs.push_back({text,0,baseline-(italic?italicAscent:uprightAscent)*size,size,italic});
    return box;
}
// One or two dots centred over the ink of a single symbol, or over any box.
Box dotted(Gdiplus::Graphics& g,const std::wstring& text,bool italic,Box box,std::size_t count,float size) {
    (void)g;
    float centre=box.width/2,top=-box.above+size*.1f;
    if(text.size()==1) {
        const auto bounds=ink(text,size,italic);
        const float origin=box.glyphs.empty()?0:box.glyphs.front().y;
        centre=bounds.X+bounds.Width/2+(italic?size*.03f:0);top=origin+bounds.Y;
    }
    // At label sizes size*.062 is under a pixel and vanishes when rotated (y-axis titles).
    const float radius=std::max(size*.075f,1.25f),y=top-size*.14f-radius*.5f,step=std::max(size*.2f,4*radius);
    for(std::size_t i=0;i<count;++i) box.dots.push_back({centre+(float(i)-float(count-1)/2)*step,y,radius});
    box.above=std::max(box.above,-y+radius+size*.04f);
    return box;
}
Box layout(Gdiplus::Graphics&,const std::vector<MathTextSpan>&,float);
// Text whose symbols may carry combining dots (\dot in a plain label).
Box plainText(Gdiplus::Graphics& g,const std::wstring& text,float size,bool italic) {
    Box row; std::wstring run;
    const auto place=[&](const Box& box) { row.append(box,row.width,0);row.width+=box.width; };
    const auto flush=[&] { if(!run.empty()) place(textBox(g,run,size,italic)); run.clear(); };
    for(std::size_t i=0;i<text.size();++i) {
        if(i+1<text.size()&&(text[i+1]==0x0307||text[i+1]==0x0308)) {
            flush(); const std::wstring one(1,text[i]);
            place(dotted(g,one,italic,textBox(g,one,size,italic),text[i+1]==0x0307?1:2,size)); ++i;
        } else if(text[i]!=0x0307&&text[i]!=0x0308) run+=text[i];
    }
    flush();
    return row;
}
bool script(MathTextRole role) { return role==MathTextRole::subscript||role==MathTextRole::superscript; }
Box spanBox(Gdiplus::Graphics& g,const MathTextSpan& span,float size) {
    Box box;
    switch(span.role) {
    case MathTextRole::fraction: {
        const auto numerator=layout(g,span.numerator,size*.83f);
        const auto denominator=layout(g,span.denominator,size*.83f);
        box.width=std::max(numerator.width,denominator.width)+size*.3f;
        const float axis=-size*.26f,gap=size*.16f;
        box.append(numerator,(box.width-numerator.width)/2,axis-gap-numerator.below);
        box.append(denominator,(box.width-denominator.width)/2,axis+gap+denominator.above);
        box.rules.push_back({size*.05f,axis,box.width-size*.1f});
        return box;
    }
    case MathTextRole::overline:
        box=layout(g,span.numerator,size);
        box.above+=size*.06f;box.rules.push_back({0,-box.above,box.width});
        return box;
    case MathTextRole::space: box.width=size*span.space; return box;
    case MathTextRole::row: return layout(g,span.numerator,size);
    case MathTextRole::accent: {
        const bool single=span.numerator.size()==1&&span.numerator[0].numerator.empty();
        return dotted(g,single?span.numerator[0].text:std::wstring{},single&&span.numerator[0].role==MathTextRole::italic,
            layout(g,span.numerator,size),span.text.size(),size);
    }
    case MathTextRole::radical: {
        const auto inner=layout(g,span.numerator,size);
        const float sign=size*.62f,top=inner.above+size*.08f;
        box.append(inner,sign,0);box.width=sign+inner.width+size*.06f;box.above=top+size*.06f;
        box.stretched.push_back({L'√',0,-top,sign,top+inner.below*.6f,size});
        box.rules.push_back({sign,-top,inner.width+size*.06f});
        return box;
    }
    case MathTextRole::fence: {
        const auto inner=layout(g,span.numerator,size);
        // As TeX: symmetric about the math axis, covering the taller side.
        const float axis=-size*.26f,half=std::max(std::max(inner.above+axis,inner.below-axis)*.96f,size*.5f);
        const float width=size*(half>size*.9f?.42f:.34f);
        const auto delimiter=[&](wchar_t shape,float x) { box.stretched.push_back({shape,x,axis-half,width,2*half,size}); };
        float x=0;
        if(span.text.size()>0&&span.text[0]!=L'.') { delimiter(span.text[0],x);x+=width; }
        box.append(inner,x,0);x+=inner.width;
        if(span.text.size()>1&&span.text[1]!=L'.') { delimiter(span.text[1],x);x+=width; }
        box.width=x;box.above=std::max(box.above,half-axis);box.below=std::max(box.below,half+axis);
        return box;
    }
    case MathTextRole::subscript:
    case MathTextRole::superscript:
        return layout(g,span.numerator.empty()?parseMathText(span.text):span.numerator,size*.7f);
    default: return plainText(g,span.text,size,span.role==MathTextRole::italic);
    }
}
Box layout(Gdiplus::Graphics& g,const std::vector<MathTextSpan>& spans,float size) {
    Box row;
    for(std::size_t i=0;i<spans.size();++i) {
        const auto& span=spans[i];
        if(span.role==MathTextRole::largeOperator) {   // its limits beneath and above
            const float big=size*1.45f;
            const auto bounds=ink(span.text,big,false);
            Box box;box.width=bounds.Width+size*.16f;
            const float axis=-size*.26f,top=axis-bounds.Height/2;
            box.glyphs.push_back({span.text,size*.08f-bounds.X,top-bounds.Y,big,false});
            box.above=-top+size*.06f;box.below=top+bounds.Height+size*.06f;
            for(;i+1<spans.size()&&script(spans[i+1].role);++i) {
                const auto limit=spanBox(g,spans[i+1],size);
                const float widen=std::max(0.f,limit.width-box.width)/2;
                if(widen>0) { Box wider;wider.append(box,widen,0);wider.width=limit.width;box=std::move(wider); }
                const bool under=spans[i+1].role==MathTextRole::subscript;
                box.append(limit,(box.width-limit.width)/2,under?top+bounds.Height+limit.above*.95f:top-limit.below-size*.02f);
            }
            row.append(box,row.width,0);row.width+=box.width+size*.1f;
            continue;
        }
        if(script(span.role)) {   // a subscript and a superscript on one base stand over each other
            float width=0;
            const float above=std::max(0.f,(i?spanBox(g,spans[i-1],size).above:0)-size*.9f);   // tall bases lift it
            for(bool first=true;i<spans.size()&&script(spans[i].role)&&(first||spans[i].role!=spans[i-1].role);++i) {
                first=false;
                const auto box=spanBox(g,spans[i],size);
                row.append(box,row.width+size*.03f,spans[i].role==MathTextRole::subscript?size*.26f:-size*.45f-above);
                width=std::max(width,box.width+size*.05f);
            }
            --i;row.width+=width;
            continue;
        }
        const auto box=spanBox(g,span,size);
        row.append(box,row.width,0);row.width+=box.width;
        // Room for a slant before an upright symbol.
        if(span.role==MathTextRole::italic&&i+1<spans.size()&&spans[i+1].role!=MathTextRole::subscript
            &&spans[i+1].role!=MathTextRole::space) row.width+=size*.05f;
    }
    return row;
}
Box formulaBox(Gdiplus::Graphics& g,const std::wstring& text,float size) {
    return layout(g,isFormula(text)?parseTexMath(text):parseMathText(text),size);
}
void drawStretched(Gdiplus::Graphics& g,const Stretched& item,float x,float y,Gdiplus::Color color) {
    const float left=x+item.x,top=y+item.y,bottom=top+item.height,stroke=std::max(1.f,item.size*.06f);
    Gdiplus::Pen pen(color,stroke);
    if(item.shape==L'√') {
        const Gdiplus::PointF hook[]{{left+item.width*.08f,bottom-item.height*.38f},{left+item.width*.28f,bottom-item.height*.46f},
            {left+item.width*.56f,bottom},{left+item.width,top}};
        pen.SetLineJoin(Gdiplus::LineJoinMiter);g.DrawLines(&pen,hook,4);
        return;
    }
    if(item.shape==L'['||item.shape==L']') {
        const bool open=item.shape==L'[';
        const float stem=left+item.width*(open?.35f:.65f),tip=left+item.width*(open?.8f:.2f);
        const Gdiplus::PointF corner[]{{tip,top},{stem,top},{stem,bottom},{tip,bottom}};
        g.DrawLines(&pen,corner,4);
        return;
    }
    if(item.shape==L'|') { g.DrawLine(&pen,left+item.width/2,top,left+item.width/2,bottom);return; }
    // Parentheses and braces: the font's glyph, stretched to the height.
    Gdiplus::GraphicsPath path;Gdiplus::FontFamily family(L"Cambria Math");Gdiplus::RectF bounds;
    path.AddString(&item.shape,1,&family,Gdiplus::FontStyleRegular,item.size,Gdiplus::PointF{},Gdiplus::StringFormat::GenericTypographic());
    path.GetBounds(&bounds);
    if(!(bounds.Width>0)||!(bounds.Height>0)) return;
    const float across=std::min(1.5f,item.width*.72f/bounds.Width);
    Gdiplus::Matrix place(across,0,0,item.height/bounds.Height,left+(item.width-across*bounds.Width)/2-bounds.X*across,
        top-bounds.Y*item.height/bounds.Height);
    path.Transform(&place);
    Gdiplus::SolidBrush brush(color);g.FillPath(&brush,&path);
}
float fontSize(HFONT font) {
    LOGFONTW info{};GetObjectW(font,sizeof(info),&info);
    return std::max(14.0f,static_cast<float>(std::abs(info.lfHeight)));
}
}
float scientificTextScale(HFONT font) { return fontSize(font) / 14.f; }
Gdiplus::SizeF measureMathText(Gdiplus::Graphics& g,const std::wstring& text,HFONT font) {
    return measureMathTextPixels(g,text,fontSize(font));
}
Gdiplus::SizeF measureMathTextPixels(Gdiplus::Graphics& g,const std::wstring& text,float pixels) {
    const auto box=formulaBox(g,text,pixels);
    return {box.width,box.above+box.below};
}
void drawMathText(Gdiplus::Graphics& g,const std::wstring& text,
    const Gdiplus::RectF& area,HFONT font,COLORREF color,Gdiplus::StringAlignment alignment) {
    drawMathTextPixels(g,text,area,fontSize(font),color,alignment);
}
static void drawBox(Gdiplus::Graphics& g,const Box& box,float x,float baseline,COLORREF color) {
    const auto state=g.Save();
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    Gdiplus::SolidBrush brush(theme::color(color));
    Gdiplus::StringFormat format(Gdiplus::StringFormat::GenericTypographic());
    format.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    for(const auto& glyph:box.glyphs) {
        const auto display=mathFont(glyph.size,glyph.italic);
        g.DrawString(glyph.text.c_str(),-1,&display,Gdiplus::PointF{x+glyph.x,baseline+glyph.y},
            &format,&brush);
    }
    Gdiplus::Pen pen(theme::color(color),1.0f);
    for(const auto& rule:box.rules)
        g.DrawLine(&pen,x+rule.x,baseline+rule.y,x+rule.x+rule.width,baseline+rule.y);
    for(const auto& dot:box.dots)
        g.FillEllipse(&brush,x+dot.x-dot.radius,baseline+dot.y-dot.radius,2*dot.radius,2*dot.radius);
    for(const auto& item:box.stretched) drawStretched(g,item,x,baseline,theme::color(color));
    g.Restore(state);
}
void drawMathTextPixels(Gdiplus::Graphics& g,const std::wstring& text,
    const Gdiplus::RectF& area,float pixels,COLORREF color,Gdiplus::StringAlignment alignment) {
    const auto box=formulaBox(g,text,pixels);
    float x=area.X;
    if(alignment==Gdiplus::StringAlignmentCenter) x+=(area.Width-box.width)/2;
    if(alignment==Gdiplus::StringAlignmentFar) x+=area.Width-box.width;
    const float baseline=area.Y+(area.Height-box.above-box.below)/2+box.above;
    drawBox(g,box,x,baseline,color);
}

MathTextExtent measureInlineMath(Gdiplus::Graphics& g,const std::wstring& tex,float pixels) {
    const auto box=layout(g,parseTexMath(tex),pixels);
    return {box.width,box.above,box.below};
}
void drawInlineMath(Gdiplus::Graphics& g,const std::wstring& tex,float x,float baseline,float pixels,COLORREF color) {
    drawBox(g,layout(g,parseTexMath(tex),pixels),x,baseline,color);
}
int mathTextWidth(HDC dc,const std::wstring& text,HFONT font) {
    Gdiplus::Graphics g(dc);
    return static_cast<int>(std::ceil(measureMathText(g,text,font).Width));
}
int drawMathText(HDC dc,const std::wstring& text,const RECT& area,HFONT font,COLORREF color,Gdiplus::StringAlignment alignment) {
    Gdiplus::Graphics g(dc);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    drawMathText(g,text,{float(area.left),float(area.top),float(area.right-area.left),float(area.bottom-area.top)},font,color,alignment);
    return static_cast<int>(std::ceil(measureMathText(g,text,font).Width));
}
namespace {
struct DisplayLine { Box box; float anchor{}; bool aligned=false; };
struct Display { std::vector<DisplayLine> lines; float left{},width{},height{},gap{}; };
Display displayMath(Gdiplus::Graphics& g,const std::wstring& source,float size) {
    Display out;out.gap=size*.42f;
    float left=0,right=0,loose=0;
    for(std::size_t at=0;at<=source.size();) {
        const auto end=std::min(source.find(L'\n',at),source.size());
        const auto text=source.substr(at,end-at);at=end+1;
        if(text.empty()) continue;
        DisplayLine line;line.box=layout(g,parseTexMath(text),size);
        const auto equals=text.find(L'=');
        line.aligned=equals!=std::wstring::npos&&text.compare(0,5,L"\\text")!=0;
        if(line.aligned) {
            line.anchor=layout(g,parseTexMath(text.substr(0,equals)),size).width;
            left=std::max(left,line.anchor);right=std::max(right,line.box.width-line.anchor);
        } else loose=std::max(loose,line.box.width);
        out.height+=line.box.above+line.box.below+(out.lines.empty()?0:out.gap);
        out.lines.push_back(std::move(line));
    }
    out.width=std::max(left+right,loose);out.left=left+(out.width-left-right)/2;
    return out;
}
}
Gdiplus::SizeF measureDisplayMath(Gdiplus::Graphics& g,const std::wstring& lines,float pixels) {
    const auto all=displayMath(g,lines,pixels);
    return {all.width,all.height};
}
void drawDisplayMath(Gdiplus::Graphics& g,const std::wstring& lines,const Gdiplus::RectF& area,float pixels,COLORREF color) {
    auto all=displayMath(g,lines,pixels);
    if(const float fit=std::min(area.Width/std::max(1.f,all.width),area.Height/std::max(1.f,all.height));fit<1)
        all=displayMath(g,lines,pixels*fit*.99f);
    float y=area.Y+(area.Height-all.height)/2;
    for(const auto& line:all.lines) {
        const float x=line.aligned?area.X+(area.Width-all.width)/2+all.left-line.anchor:area.X+(area.Width-line.box.width)/2;
        drawBox(g,line.box,x,y+line.box.above,color);
        y+=line.box.above+line.box.below+all.gap;
    }
}
}
