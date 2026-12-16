// Self-contained interactive HTML of a Viewer payload (PlotSvg.hpp payloadHtml). The page holds the
// plotted samples (already in the figure's value scale and projection) and a short script that
// draws them on HTML canvases (WHATWG HTML Living Standard, canvas 2D context); it needs no network.
#include "PlotSvg.hpp"
#include "PlotExportData.hpp"

#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;

json::Value numbers(const std::vector<double>& values) {
    json::Value::Array out;
    out.reserve(values.size());
    for (const double value : values) out.emplace_back(std::isfinite(value) ? json::Value(value) : json::Value{});
    return json::Value(std::move(out));
}

json::Value texts(const std::vector<std::string>& values) {
    json::Value::Array out;
    for (const auto& value : values) out.emplace_back(value.empty() ? json::Value{} : json::Value(value));
    return json::Value(std::move(out));
}

json::Value traceJson(const Figure& figure, const Trace& trace, std::size_t index) {
    json::Value::Object out{{"label", json::Value(plainLabel(trace.label))}, {"color", json::Value(exportColor(trace, index))},
                            {"style", json::Value(trace.lineStyle)},
                            {"marker", json::Value(trace.marker || trace.lineStyle == "markers")}};
    if (trace.rightAxis) out["right"] = json::Value(true);  // reads off the figure's right ordinate
    if (trace.heatmap) {  // one colour per cell, on the trace's own axes
        if (const auto cells = exportHeatmap(figure, trace)) {
            out["heat"] = texts(cells->colors);
            out["xe"] = numbers(cells->xEdges);
            out["ye"] = numbers(cells->yEdges);
        } else out["heat"] = json::Value(json::Value::Array{});
        return json::Value(std::move(out));
    }
    const auto p = projectedTrace(figure, trace);
    std::vector<double> y = p.y;
    if (figure.kind != "three_d") {
        const auto scale = ordinateScale(figure);
        for (auto& value : y) value = scale.forward(value);
    }
    out["x"] = numbers(p.x);
    out["y"] = numbers(y);
    return json::Value(std::move(out));
}

json::Value payloadJson(const Payload& payload, const PlotExportOptions& options) {
    json::Value::Array pages;
    for (int page = 0; page < pageCount(payload); ++page) {
        json::Value::Array figures;
        for (const auto index : pageFigures(payload, page)) {
            const auto& figure = payload.figures[index];
            json::Value::Array traces;
            for (std::size_t t = 0; t < figure.traces.size(); ++t) traces.push_back(traceJson(figure, figure.traces[t], t));
            json::Value::Object item{{"title", json::Value(plainLabel(figure.title))}, {"x_label", json::Value(plainLabel(figure.xLabel))},
                {"y_label", json::Value(plainLabel(figure.yLabel) + (figure.kind == "three_d" ? "" : ordinateScale(figure).kind
                    == ValueScaleKind::logarithmic ? " (log10)" : ordinateScale(figure).kind
                    == ValueScaleKind::symmetric_log ? " (symlog)" : ""))},
                {"traces", json::Value(std::move(traces))}};
            const auto home = exportLimits(figure, options);
            item["home"] = numbers({home.x0, home.x1, home.y0, home.y1});
            json::Value::Array named;
            for (const auto t : legendTraces(figure, false)) if (named.size() < 8) named.emplace_back(static_cast<double>(t));
            item["named"] = json::Value(std::move(named));
            if (const auto bar = exportColorbar(figure)) {
                json::Value::Array ticks;
                for (const auto& [fraction, text] : bar->ticks)
                    ticks.emplace_back(json::Value::Array{json::Value(fraction), json::Value(text)});
                item["bar"] = json::Value(json::Value::Object{{"colors", texts(bar->colors)}, {"ticks", json::Value(std::move(ticks))},
                                                              {"label", json::Value(plainLabel(bar->label))}});
            }
            if (!figure.table.empty()) {
                json::Value::Array rows;
                for (const auto& [name, value] : figure.table) rows.push_back(texts({name, value}));
                item["table"] = json::Value(std::move(rows));
            }
            json::Value::Array spans;
            for (const auto& span : figure.spans)
                spans.emplace_back(json::Value::Object{{"a", json::Value(span.start)}, {"b", json::Value(span.stop)},
                    {"label", json::Value(plainLabel(span.label))}, {"color", json::Value(span.color)}});
            item["spans"] = json::Value(std::move(spans));
            item["y_color"] = json::Value(figure.yColor);
            item["kind"] = json::Value(figure.kind);
            item["legend"] = json::Value(figure.legendPlacement);
            item["legend_columns"] = json::Value(static_cast<double>(figure.legendColumns));
            // The right ordinate (value = (plotted - offset) / scale) and stacked bands, on linear plots.
            if (figure.rightAxis && figure.kind != "three_d" && ordinateScale(figure).kind == ValueScaleKind::linear) {
                const auto& axis = *figure.rightAxis;
                json::Value::Object right{{"label", json::Value(plainLabel(axis.label))},
                                          {"scale", json::Value(axis.scale)}, {"offset", json::Value(axis.offset)}, {"color", json::Value(axis.color)}};
                if (axis.leftBand && axis.rightBand) {
                    right["left_band"] = numbers({axis.leftBand->first, axis.leftBand->second});
                    right["right_band"] = numbers({axis.rightBand->first, axis.rightBand->second});
                }
                item["right"] = json::Value(std::move(right));
            }
            figures.emplace_back(std::move(item));
        }
        const auto label = static_cast<std::size_t>(page) < payload.pageLabels.size()
            ? payload.pageLabels[static_cast<std::size_t>(page)] : "Page " + std::to_string(page + 1);
        pages.emplace_back(json::Value::Object{{"label", json::Value(label)}, {"figures", json::Value(std::move(figures))}});
    }
    return json::Value(json::Value::Object{{"columns", json::Value(static_cast<double>(std::max(1, payload.columns)))},
                                           {"text", json::Value(payload.exportTextScale())},
                                           {"pages", json::Value(std::move(pages))}});
}

constexpr const char* kScript = R"JS(
const D=JSON.parse(document.getElementById('dsl-data').textContent),K=D.text||1,F=s=>s*K+'px Segoe UI,Helvetica,sans-serif';
const root=document.getElementById('dsl-root'),tabs=document.getElementById('dsl-tabs');
function nice(a,b){const r=(b-a)/5,m=Math.pow(10,Math.floor(Math.log10(r))),f=r/m,s=m*(f<1.5?1:f<3.5?2:f<7.5?5:10),t=[];for(let v=Math.ceil(a/s)*s;v<=b+1e-9*(b-a);v+=s)t.push(Math.abs(v)<1e-12*(b-a)?0:v);return t;}
function fmt(v){return Math.abs(v)>=1e4||(Math.abs(v)<1e-3&&v!==0)?v.toExponential(2):(+v.toPrecision(4)).toString();}
function panel(f){const box=document.createElement('div');box.className='fig';
 if(f.table){const t=document.createElement('table'),h=document.createElement('caption');h.textContent=f.title;t.append(h);for(const r of f.table){const e=t.insertRow();for(const v of r)e.insertCell().textContent=v;}box.append(t);return box;}
 const c=document.createElement('canvas'),o=document.createElement('div');o.className='readout';box.append(c,o);
 let L=f.home.slice();const home=f.home;const R=f.right,B=f.bar,W=()=>c.clientWidth,H=()=>c.clientHeight,m={l:64*K,r:(R?78*K:16)+(B?62*K:0),t:(f.title?30:10)*K,b:44*K};
 if(f.legend==='bottom')m.b+=20*K;
 const sx=x=>m.l+(x-L[0])/(L[1]-L[0])*(W()-m.l-m.r),sy=y=>H()-m.b-(y-L[2])/(L[3]-L[2])*(H()-m.t-m.b);
 const ix=p=>L[0]+(p-m.l)/(W()-m.l-m.r)*(L[1]-L[0]),iy=p=>L[2]+(H()-m.b-p)/(H()-m.t-m.b)*(L[3]-L[2]);
 const entries=f.named.map(k=>({t:f.traces[k],col:f.traces[k].color}));
 let place=null;
 function dash(g,s){g.setLineDash(s==='dash'||s==='time-dash'?[7,4]:s==='dot'?[1.5,3]:s==='dash-dot'?[7,3,1.5,3]:[]);}
 function sample(g,e,x,y){g.strokeStyle=g.fillStyle=e.col;if(e.t.marker){g.setLineDash([]);g.beginPath();g.arc(x+9*K,y,3,0,7);g.fill();}else{g.lineWidth=2;dash(g,e.t.style);g.beginPath();g.moveTo(x,y);g.lineTo(x+18*K,y);g.stroke();}}
 // Legend placement, decided once on the home view: inside, in the first corner with no data
 // under it; a time or spectrum plot with data in every corner, or "top", gets one row under the title.
 function decide(g){if(!entries.length)return {kind:'none'};g.font=F(11);
  const bw=Math.max(...entries.map(e=>26*K+g.measureText(e.t.label).width)),bh=(16*entries.length+4)*K;
  if(f.legend==='none')return {kind:'none'};if(f.legend==='top')return {kind:'row'};if(f.legend==='bottom')return {kind:'below'};
  if(f.legend==='right'){m.r+=bw+16*K;return {kind:'corner',x:W()-m.r+12*K+(B?62*K:0),y:m.t};}
  if(f.legend==='left'){m.l+=bw+16*K;return {kind:'corner',x:8,y:m.t};}
  const pw=W()-m.l-m.r,ph=H()-m.t-m.b,cs=[[m.l+pw-bw-6,m.t+6],[m.l+6,m.t+6],[m.l+pw-bw-6,m.t+ph-bh-6],[m.l+6,m.t+ph-bh-6]],searched=true;
  const named={'top-right':0,'top-left':1,'bottom-right':2,'bottom-left':3}[f.legend];if(named!==undefined)return {kind:'corner',x:cs[named][0],y:cs[named][1]};
  for(const q of cs){let clear=true;if(searched)for(const t of f.traces){if(!t.x||!clear)continue;for(let i=0;i<t.x.length;i++){if(t.x[i]==null||t.y[i]==null)continue;const px=sx(t.x[i]),py=sy(t.y[i]);if(px>=q[0]-4&&px<=q[0]+bw+4&&py>=q[1]-4&&py<=q[1]+bh+4){clear=false;break;}}}
   if(clear)return {kind:'corner',x:q[0],y:q[1]};}
  return f.legend?{kind:'corner',x:cs[0][0],y:cs[0][1]}:{kind:'row'};}
 function legend(g){g.font=F(11);g.textAlign='left';
  if(place.kind==='row'||place.kind==='below'){const ws=entries.map(e=>44*K+g.measureText(e.t.label).width);let x=Math.max(8,(W()-ws.reduce((a,b)=>a+b,0)+18*K)/2);
   const y=place.kind==='row'?m.t-12*K:H()-10*K;entries.forEach((e,k)=>{sample(g,e,x,y);g.fillStyle='#111';g.fillText(e.t.label,x+24*K,y+4*K);x+=ws[k];});}
  else if(place.kind==='corner')entries.forEach((e,k)=>{const y=place.y+(10+16*k)*K;sample(g,e,place.x+2,y);g.fillStyle='#111';g.fillText(e.t.label,place.x+26*K,y+4*K);});
  g.setLineDash([]);}
 function yTick(g,at,text,right){g.beginPath();g.moveTo(m.l,sy(at));g.lineTo(W()-m.r,sy(at));g.stroke();g.textAlign=right?'left':'right';g.fillText(text,right?W()-m.r+5:m.l-5,sy(at)+4*K);}
 function yTitle(g,text,lo,hi,right){if(!text)return;const a=Math.max(L[2],Math.min(lo,hi)),b=Math.min(L[3],Math.max(lo,hi));if(!(b>a))return;g.save();g.translate(right?W()-m.r+62*K:14*K,(sy(a)+sy(b))/2);g.rotate(-Math.PI/2);g.textAlign='center';g.fillText(text,0,0);g.restore();}
 function draw(){const r=window.devicePixelRatio||1;c.width=W()*r;c.height=H()*r;const g=c.getContext('2d');g.setTransform(r,0,0,r,0,0);g.clearRect(0,0,W(),H());
  if(!place){const saved=L;L=home;place=decide(g);L=saved;if(place.kind==='row')m.t+=20*K;}
  g.font=F(13);g.fillStyle='#111';g.textAlign='center';g.fillText(f.title,W()/2,18*K);g.font=F(11);
  g.strokeStyle='#e5e5e5';for(const t of nice(L[0],L[1])){g.beginPath();g.moveTo(sx(t),m.t);g.lineTo(sx(t),H()-m.b);g.stroke();g.fillText(fmt(t),sx(t),H()-m.b+14*K);}
  if(R&&R.left_band&&R.right_band){  // stacked axes: each band its own ticks, in its own units
   const lb=R.left_band,rb=R.right_band,lo=Math.max(L[2],lb[0]),hi=Math.min(L[3],lb[1]);if(hi>lo)for(const t of nice(lo,hi))yTick(g,t,fmt(t),false);
   const a=Math.max(L[2],rb[0]),b=Math.min(L[3],rb[1]);if(b>a)for(const v of nice((a-R.offset)/R.scale,(b-R.offset)/R.scale))yTick(g,R.offset+R.scale*v,fmt(v),true);
   yTitle(g,f.y_label,lb[0],lb[1],false);yTitle(g,R.label,rb[0],rb[1],true);}
  else{for(const t of nice(L[2],L[3])){yTick(g,t,fmt(t),false);if(R){g.textAlign='left';g.fillText(fmt((t-R.offset)/R.scale),W()-m.r+5,sy(t)+4*K);}}
   yTitle(g,f.y_label,L[2],L[3],false);if(R)yTitle(g,R.label,L[2],L[3],true);}
  g.textAlign='center';g.fillText(f.x_label,(m.l+W()-m.r)/2,H()-8);
  if(B){const n=B.colors.length,x=W()-m.r+(R?62*K:0)+10*K,y=m.t+16*K,h=H()-m.b-y;B.colors.forEach((q,i)=>{g.fillStyle=q;g.fillRect(x,y+h*(n-1-i)/n,12*K,h/n+.5);});
   g.fillStyle='#111';g.textAlign='left';for(const q of B.ticks)g.fillText(q[1],x+16*K,y+h*(1-q[0])+4*K);g.textAlign='right';g.fillText(B.label,W()-4,m.t+8*K);}
  g.save();g.beginPath();g.rect(m.l,m.t,W()-m.l-m.r,H()-m.t-m.b);g.clip();
  for(const s of f.spans||[]){const a=sx(s.a),b=sx(s.b);g.fillStyle=s.color;g.globalAlpha=.14;g.fillRect(a,m.t,b-a,H()-m.t-m.b);g.globalAlpha=1;if(s.label){g.textAlign='center';g.fillText(s.label,(Math.max(a,m.l)+Math.min(b,W()-m.r))/2,m.t+14*K);}}
  f.traces.forEach(t=>{const col=t.color;if(t.heat){const n=t.xe?t.xe.length-1:0;for(let q=0;q<t.heat.length;q++){if(!t.heat[q])continue;const j=q%n,i=(q-j)/n,a=sx(t.xe[j]),b=sx(t.xe[j+1]),u=sy(t.ye[i]),v=sy(t.ye[i+1]);g.fillStyle=t.heat[q];g.fillRect(Math.min(a,b),Math.min(u,v),Math.abs(b-a)+.5,Math.abs(v-u)+.5);}return;}
   g.strokeStyle=g.fillStyle=col;g.lineWidth=1.4;dash(g,t.style);
   if(t.marker){for(let i=0;i<t.x.length;i++)if(t.x[i]!=null&&t.y[i]!=null){g.beginPath();g.arc(sx(t.x[i]),sy(t.y[i]),2.5,0,7);g.fill();}}
   else{g.beginPath();let pen=false;for(let i=0;i<t.x.length;i++){if(t.x[i]==null||t.y[i]==null){pen=false;continue;}pen?g.lineTo(sx(t.x[i]),sy(t.y[i])):g.moveTo(sx(t.x[i]),sy(t.y[i]));pen=true;}g.stroke();}});
  g.restore();g.strokeStyle='#555';g.setLineDash([]);g.strokeRect(m.l,m.t,W()-m.l-m.r,H()-m.t-m.b);legend(g);}
 c.addEventListener('wheel',e=>{e.preventDefault();const k=e.deltaY>0?1.2:1/1.2,x=ix(e.offsetX),y=iy(e.offsetY);L=[x+(L[0]-x)*k,x+(L[1]-x)*k,y+(L[2]-y)*k,y+(L[3]-y)*k];draw();});
 let drag=null;c.addEventListener('mousedown',e=>drag=[e.offsetX,e.offsetY,L.slice()]);window.addEventListener('mouseup',()=>drag=null);
 c.addEventListener('mousemove',e=>{if(drag){const d=drag[2],dx=(e.offsetX-drag[0])/(W()-m.l-m.r)*(d[1]-d[0]),dy=(e.offsetY-drag[1])/(H()-m.t-m.b)*(d[3]-d[2]);L=[d[0]-dx,d[1]-dx,d[2]+dy,d[3]+dy];draw();return;}
  let best=null,bd=144;f.traces.forEach(t=>{if(!t.x)return;for(let i=0;i<t.x.length;i++){if(t.x[i]==null||t.y[i]==null)continue;const q=(sx(t.x[i])-e.offsetX)**2+(sy(t.y[i])-e.offsetY)**2;
   if(q<bd){bd=q;best=[t.label,t.x[i],t.right&&R?(t.y[i]-R.offset)/R.scale:t.y[i]];}}});
  o.textContent=best?(best[0]?best[0]+': ':'')+'('+fmt(best[1])+', '+fmt(best[2])+')':'x = '+fmt(ix(e.offsetX))+', y = '+fmt(iy(e.offsetY));});
 c.addEventListener('dblclick',()=>{L=home.slice();draw();});new ResizeObserver(draw).observe(c);return box;}
function show(p){root.replaceChildren();root.style.gridTemplateColumns='repeat('+Math.min(D.columns,Math.max(1,D.pages[p].figures.length))+',1fr)';for(const f of D.pages[p].figures)root.append(panel(f));[...tabs.children].forEach((b,i)=>b.classList.toggle('on',i===p));}
D.pages.forEach((p,i)=>{const b=document.createElement('button');b.textContent=p.label;b.onclick=()=>show(i);tabs.append(b);});if(D.pages.length<2)tabs.style.display='none';show(0);
)JS";

}  // namespace

std::string payloadHtml(const Payload& payload, const std::string& title, const PlotExportOptions& options) {
    auto data = json::dump(payloadJson(exportSelection(payload, options), options));
    std::string safe;  // keep "</script>" out of the embedded JSON
    for (const char c : data) { if (c == '<') safe += "\\u003c"; else safe += c; }
    std::string heading;
    for (const char c : title) { if (c == '<') heading += "&lt;"; else if (c == '&') heading += "&amp;"; else heading += c; }
    std::ostringstream out;
    out << "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" "
           "content=\"width=device-width,initial-scale=1\"><title>" << heading << "</title><style>"
           "body{margin:0;font:14px Segoe UI,Helvetica,sans-serif;background:#f6f7f9;color:#16202b}"
           "h1{font-size:18px;margin:14px 18px 6px}#dsl-tabs{margin:0 18px}#dsl-tabs button{margin:0 4px 6px 0;"
           "padding:4px 10px;border:1px solid #c9d1da;background:#fff;border-radius:6px;cursor:pointer}"
           "#dsl-tabs button.on{background:#0f766e;color:#fff}#dsl-root{display:grid;gap:12px;padding:0 18px 18px}"
           ".fig{background:#fff;border:1px solid #c9d1da;border-radius:8px;position:relative}"
           ".fig canvas{width:100%;height:420px;display:block;cursor:crosshair}"
           ".fig table{width:100%;border-collapse:collapse}.fig caption{font-weight:600;padding:8px}"
           ".fig td{border-top:1px solid #e5e5e5;padding:3px 12px}.fig td+td{text-align:right}"
           ".readout{position:absolute;right:10px;bottom:6px;font-size:11px;color:#5b6876}</style></head><body>"
        << "<h1>" << heading << "</h1><div id=\"dsl-tabs\"></div><div id=\"dsl-root\"></div>"
        << "<script type=\"application/json\" id=\"dsl-data\">" << safe << "</script><script>" << kScript
        << "</script></body></html>";
    return out.str();
}

}  // namespace dsl
