#include "TrajectoryGif.hpp"
#include <algorithm>

#include <gdiplus.h>
#include <wincodec.h>
#include <wrl/client.h>
#include <stdexcept>

namespace dsl {
namespace {
using Microsoft::WRL::ComPtr;
constexpr UINT kFrameSize = 480;
constexpr UINT kStride = kFrameSize * 4;

void require(HRESULT result, const char* message) {
    if (FAILED(result)) throw std::runtime_error(message);
}

class FrameSurface {
public:
    FrameSurface() {
        require(CoInitializeEx(nullptr, COINIT_MULTITHREADED), "Could not initialize the GIF encoder");
    }
    ~FrameSurface() {
        if (parent) DestroyWindow(parent);
        if (gdiplus) Gdiplus::GdiplusShutdown(gdiplus);
        CoUninitialize();
    }

    void create() {
        Gdiplus::GdiplusStartupInput input;
        if (Gdiplus::GdiplusStartup(&gdiplus, &input, nullptr) != Gdiplus::Ok)
            throw std::runtime_error("Could not initialize the animation renderer");
        const auto instance = GetModuleHandleW(nullptr);
        parent = CreateWindowExW(WS_EX_NOACTIVATE | WS_EX_TOOLWINDOW, L"STATIC", L"",
            WS_POPUP, 0, 0, kFrameSize, kFrameSize, nullptr, nullptr, instance, nullptr);
    }

    ULONG_PTR gdiplus{};
    HWND parent{};
};

void writeFrame(IWICImagingFactory& factory, IWICBitmapEncoder& encoder,
                Gdiplus::Bitmap& bitmap, IWICPalette& palette, bool first,
                unsigned frameMilliseconds) {
    Gdiplus::BitmapData pixels;
    Gdiplus::Rect bounds(0, 0, kFrameSize, kFrameSize);
    if (bitmap.LockBits(&bounds, Gdiplus::ImageLockModeRead, PixelFormat32bppRGB, &pixels) != Gdiplus::Ok)
        throw std::runtime_error("Could not read a trajectory frame");
    ComPtr<IWICBitmap> rgb;
    const auto result = factory.CreateBitmapFromMemory(kFrameSize, kFrameSize, GUID_WICPixelFormat32bppBGR,
        kStride, kStride * kFrameSize, static_cast<BYTE*>(pixels.Scan0), &rgb);
    bitmap.UnlockBits(&pixels);
    require(result, "Could not read the rendered frame");
    if (first) {
        require(palette.InitializeFromBitmap(rgb.Get(), 256, FALSE), "Could not create the GIF palette");
        require(encoder.SetPalette(&palette), "Could not set the animation palette");
    }
    ComPtr<IWICFormatConverter> indexed;
    require(factory.CreateFormatConverter(&indexed), "Could not initialize GIF color conversion");
    require(indexed->Initialize(rgb.Get(), GUID_WICPixelFormat8bppIndexed,
        WICBitmapDitherTypeNone, &palette, 0.0, WICBitmapPaletteTypeCustom), "Could not convert the frame colors");

    ComPtr<IWICBitmapFrameEncode> frame;
    ComPtr<IPropertyBag2> properties;
    require(encoder.CreateNewFrame(&frame, &properties), "Could not create a GIF frame");
    require(frame->Initialize(properties.Get()), "Could not initialize a GIF frame");
    require(frame->SetSize(kFrameSize, kFrameSize), "Could not size a GIF frame");
    WICPixelFormatGUID format = GUID_WICPixelFormat8bppIndexed;
    require(frame->SetPixelFormat(&format), "Could not set the GIF pixel format");
    require(frame->SetPalette(&palette), "Could not apply the animation palette");
    ComPtr<IWICMetadataQueryWriter> metadata;
    require(frame->GetMetadataQueryWriter(&metadata), "Could not specify GIF frame timing");
    PROPVARIANT delay{};
    delay.vt = VT_UI2;
    delay.uiVal = static_cast<unsigned short>(std::clamp(frameMilliseconds / 10, 2u, 65535u));
    require(metadata->SetMetadataByName(L"/grctlext/Delay", &delay), "Could not set GIF frame timing");
    require(frame->WriteSource(indexed.Get(), nullptr), "Could not write a GIF frame");
    require(frame->Commit(), "Could not finish a GIF frame");
}
}

std::vector<unsigned char> renderTrajectoryGif(
    const std::vector<std::shared_ptr<Payload>>& frames,
    const std::map<std::size_t, Plot3DCameraState>& cameras, unsigned frameMilliseconds) {
    if (frames.size() < 2) throw std::runtime_error("An animation needs at least two trajectories");
    FrameSurface surface;
    surface.create();
    theme::Fonts fonts(frames.front()->plotFontScale());
    PlotCanvas canvas;
    if (!surface.parent || !PlotCanvas::registerClass(GetModuleHandleW(nullptr)) || !canvas.create(surface.parent, fonts))
        throw std::runtime_error("Could not create an offscreen trajectory plot");
    MoveWindow(canvas.handle(), 0, 0, kFrameSize, kFrameSize, FALSE);

    ComPtr<IWICImagingFactory> factory;
    require(CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&factory)),
        "Could not open the Windows image encoder");
    ComPtr<IStream> stream;
    require(CreateStreamOnHGlobal(nullptr, TRUE, &stream), "Could not open the GIF buffer");
    ComPtr<IWICBitmapEncoder> encoder;
    require(factory->CreateEncoder(GUID_ContainerFormatGif, nullptr, &encoder), "Could not open the GIF encoder");
    require(encoder->Initialize(stream.Get(), WICBitmapEncoderNoCache), "Could not initialize the GIF stream");
    ComPtr<IWICPalette> palette;
    require(factory->CreatePalette(&palette), "Could not allocate the animation palette");

    Gdiplus::Bitmap bitmap(kFrameSize, kFrameSize, PixelFormat32bppRGB);
    for (std::size_t i = 0; i < frames.size(); ++i) {
        if (i == 0) {
            canvas.setPayload(frames.front());
            auto state = canvas.captureState();
            state.cameras3D = cameras;
            canvas.restoreState(std::move(state));
        } else canvas.updateTrajectoryFrame(frames[i]);
        {
            Gdiplus::Graphics graphics(&bitmap);
            const auto dc = graphics.GetHDC();
            if (!dc) throw std::runtime_error("Could not capture a trajectory frame");
            canvas.renderForExport(dc);
            graphics.ReleaseHDC(dc);
        }
        writeFrame(*factory.Get(), *encoder.Get(), bitmap, *palette.Get(), i == 0, frameMilliseconds);
    }
    require(encoder->Commit(), "Could not finish the trajectory GIF");
    STATSTG stats{};
    require(stream->Stat(&stats, STATFLAG_NONAME), "Could not size the GIF output");
    std::vector<unsigned char> gif(static_cast<std::size_t>(stats.cbSize.QuadPart));
    require(stream->Seek({}, STREAM_SEEK_SET, nullptr), "Could not read the GIF output");
    ULONG read{};
    require(stream->Read(gif.data(), static_cast<ULONG>(gif.size()), &read), "Could not read the GIF output");
    if (read != gif.size() || gif.size() < 13) throw std::runtime_error("The GIF encoder returned an incomplete file");
    // Insert the standard looping application block after the logical screen and its global palette.
    const auto paletteBytes = (gif[10] & 0x80) ? 3u * (2u << (gif[10] & 7)) : 0u;
    const unsigned char loop[]{0x21, 0xff, 11, 'N','E','T','S','C','A','P','E','2','.','0', 3, 1, 0, 0, 0};
    if (13 + paletteBytes >= gif.size()) throw std::runtime_error("The GIF encoder returned an incomplete palette");
    gif.insert(gif.begin() + 13 + paletteBytes, std::begin(loop), std::end(loop));
    return gif;
}

}  // namespace dsl
