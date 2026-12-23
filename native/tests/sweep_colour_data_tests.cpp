// Tests of the sweep colour data contract (core/SweepColourData.hpp): the label index finds orbits by row whatever the
// order a sidecar lists them in, the bulk loader reads the sidecars of an orbit list (one folder listing, six readers, and a
// missing sidecar is null and found again once written), the signature follows the orbit list and the sidecar folders, and the
// display cache round-trips a snapshot bit for bit, rejects a changed signature, a truncated file and a wrong version.
#include "../src/SidecarPack.hpp"
#include <dynsyslab/core/SweepColourData.hpp>

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {
using namespace dynsyslab::core;
namespace fs = std::filesystem;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

SweepOrbitLabels makeLabels(const std::vector<std::size_t>& rows, std::size_t bands) {
    SweepOrbitLabels labels;
    labels.source = "a";
    labels.dimension = 2;
    labels.angles = {0};
    for (const auto row : rows) {
        SweepOrbitLabel label;
        label.row = row;
        label.coordinate = 0.5 * static_cast<double>(row);
        label.period = 1;
        label.bands = bands;
        label.centroids.assign(bands * labels.dimension, 0.25);
        labels.orbits.push_back(label);
    }
    return labels;
}

void testIndex() {
    IndexedSweepLabels ordered(makeLabels({0, 1, 2}, 2));
    require(ordered.sparseRows.empty(), "rows in order need no index");
    require(ordered.find(1) && ordered.find(1)->row == 1 && !ordered.find(3), "ordered lookup");
    IndexedSweepLabels sparse(makeLabels({7, 3, 9}, 2));
    require(!sparse.sparseRows.empty(), "rows out of order are indexed");
    require(sparse.find(3) && sparse.find(3)->row == 3 && sparse.find(9) && sparse.find(9)->row == 9, "sparse lookup");
    require(!sparse.find(4), "a row the sidecar lacks is null");
}

void testLoader(const fs::path& root) {
    std::vector<SweepOrbitRef> orbits;
    for (int k = 0; k < 20; ++k) orbits.push_back({"arch" + std::to_string(k), 0, "c", double(k)});
    for (int k = 0; k < 20; k += 2) {   // more than sixteen keys takes the listed, threaded path; half the sidecars exist
        const auto path = sweepLabelsPath(root, "arch" + std::to_string(k));
        fs::create_directories(path.parent_path());
        writeSweepLabels(path, makeLabels({0}, 3));
    }
    const auto first = loadSweepLabelIndex(root, orbits);
    require(first.size() == 20, "one entry per distinct key");
    std::size_t present = 0;
    for (const auto& [key, data] : first) if (data) { ++present; require(data->find(0) && data->find(0)->bands == 3, "labels read back"); }
    require(present == 10, "exactly the written sidecars are present");
    writeSweepLabels(sweepLabelsPath(root, "arch1"), makeLabels({0}, 5));
    const auto second = loadSweepLabelIndex(root, orbits);
    require(second.at("arch1") && second.at("arch1")->find(0)->bands == 5, "a sidecar written later is found by the next call");
    require(second.at("arch0").get() == first.at("arch0").get(), "a read sidecar is shared, not read again");
    releaseSweepSidecars();
    const auto third = loadSweepLabelIndex(root, orbits);
    require(third.at("arch0") && third.at("arch0").get() != first.at("arch0").get(), "and is read again once released");
}

void testPack(const fs::path& root) {
    const auto file = root / "pack.bin";
    const std::string a = "first sidecar", b(1000, 'b');
    {
        SidecarPack pack(file);
        require(!pack.find("a.json", {10, 20}), "an absent pack is empty");
        pack.add("a.json", {10, 20}, a);
        pack.add("b.json", {11, 21}, b);
        pack.save();
    }
    const auto size = fs::file_size(file);
    {
        SidecarPack pack(file), other(file);       // two windows: the second one's entries are left out, the file stays whole
        require(pack.find("a.json", {10, 20}) == a && pack.find("b.json", {11, 21}) == b, "the bytes read back");
        require(!pack.find("a.json", {10, 22}) && !pack.find("a.json", {9, 20}), "a sidecar that changed is read again");
        pack.add("a.json", {10, 22}, "second");
        other.add("c.json", {1, 1}, "third");
        pack.save();
        other.save();
    }
    {
        SidecarPack pack(file);
        require(pack.find("a.json", {10, 22}) == std::string("second") && pack.find("b.json", {11, 21}) && !pack.find("c.json", {1, 1}), "the later entry counts");
    }
    fs::resize_file(file, size - 3);               // a crash while writing b
    SidecarPack torn(file);
    require(torn.find("a.json", {10, 20}) && !torn.find("b.json", {11, 21}), "an entry cut short is not there");
    torn.add("b.json", {11, 21}, b);
    torn.save();
    require(fs::file_size(file) == size && SidecarPack(file).find("b.json", {11, 21}) == b, "and is written over");
}

// Labels and averages from a pack equal those from the files, field by field. The files are replaced by others of the same size and
// time between the two readings, which shows where the second one read.
void testPackedIndexes(const fs::path& root) {
    std::vector<SweepOrbitRef> orbits;
    auto labels = makeLabels({0, 1}, 2);
    labels.source = "sweeps/a.npz"; labels.angles = {0}; labels.seconds = 1.5;
    auto& orbit = labels.orbits[1];
    orbit.resonance = "floquet"; orbit.multiplierReal = 0.1; orbit.multiplierImag = -0.2; orbit.exponent = 0.3; orbit.meanAngle = 0.4;
    orbit.angleSpan = 0.5; orbit.winding = 0.6; orbit.mirrorDistance = 0.7; orbit.error = "why"; orbit.radices = {2, 1}; orbit.hasRadices = true;
    orbit.start = 4; orbit.diameter = 0.8;
    SweepErgodic averages;
    averages.source = "sweeps/a.npz"; averages.box = {{-1, -2}, {1, 2}}; averages.maxWave = 3;
    averages.orbits.resize(2);
    averages.orbits[1].row = 1; averages.orbits[1].coordinate = 0.5;
    averages.orbits[1].averages.samples = 7; averages.orbits[1].averages.error = 0.25; averages.orbits[1].averages.coefficients = {{1, 2}, {3, -4}};
    for (int k = 0; k < 20; ++k) {
        const auto key = "packed" + std::to_string(k);
        orbits.push_back({key, 0, "c", double(k)});
        writeSweepLabels(sweepLabelsPath(root, key), labels);
        writeSweepErgodic(sweepErgodicPath(root, key), averages);
    }
    const auto read = loadSweepLabelIndex(root, orbits);
    const auto ergodic = loadSweepErgodicIndex(root, orbits);
    const auto spoil = [&](const fs::path& path) {
        const auto time = fs::last_write_time(path);
        const auto size = fs::file_size(path);
        { std::ofstream out(path, std::ios::binary); out << std::string(std::size_t(size), ' '); }
        fs::last_write_time(path, time);
    };
    for (const auto& ref : orbits) { spoil(sweepLabelsPath(root, ref.key)); spoil(sweepErgodicPath(root, ref.key)); }
    // The same folder by another spelling: nothing in memory under this name, and the pack of the same root.
    const auto again = root / "." ;
    const auto packed = loadSweepLabelIndex(again, orbits);
    const auto packedErgodic = loadSweepErgodicIndex(again, orbits);
    for (const auto& index : {read, packed}) {
        const auto& l = index.at("packed7");
        require(l && l->labels.source == labels.source && l->labels.angles == labels.angles && l->labels.seconds == 1.5 && l->labels.orbits.size() == 2, "labels");
        const auto& o = *l->find(1);
        require(o.coordinate == orbit.coordinate && o.period == orbit.period && o.bands == 2 && o.centroids == orbit.centroids && o.diameter == 0.8
            && o.resonance == "floquet" && o.multiplierReal == 0.1 && o.multiplierImag == -0.2 && o.exponent == 0.3 && o.meanAngle == 0.4 && o.angleSpan == 0.5
            && o.winding == 0.6 && o.mirrorDistance == 0.7 && o.error == "why" && o.radices == orbit.radices && o.hasRadices && o.start == 4, "every field of an orbit");
        require(!l->find(0)->hasRadices && l->find(0)->start == -1, "unset fields stay unset");
    }
    for (const auto& index : {ergodic, packedErgodic}) {
        const auto& e = index.at("packed7");
        require(e && e->source == averages.source && e->box.lower == averages.box.lower && e->box.upper == averages.box.upper && e->maxWave == 3 && e->orbits.size() == 2, "averages");
        const auto& o = e->orbits[1];
        require(o.row == 1 && o.coordinate == 0.5 && o.averages.samples == 7 && o.averages.error == 0.25
            && o.averages.coefficients == averages.orbits[1].averages.coefficients, "every field of an average");
    }
}

SweepColourSnapshot makeSnapshot() {
    SweepColourSnapshot snapshot;
    SweepOrbitColour a;
    a.bands = 4; a.shift = 1; a.addressBase = 7; a.labelled = true; a.band = 4; a.resonance = 5; a.attractor = 6; a.ergodic = 9; a.lambda = -0.25f;
    SweepOrbitColour b;   // unlabelled: lambda stays NaN
    snapshot.colours = {a, b};
    SweepColourMode mode;
    mode.name = "Address";
    mode.labels = {"grey", "trivial"};
    mode.colors = {"#8fa3b8", "#b49f7b"};
    mode.legend = {0, 1};
    mode.key = {{{"#257de0", "#00a888"}, "oscillating"}, {{}, "2 / 2 with usable labels"}};
    snapshot.modes = {mode, SweepColourMode{}};
    return snapshot;
}

void testCache(const fs::path& root) {
    std::vector<SweepOrbitRef> orbits{{"k", 0, "c", 1.0}, {"k", 1, "c", 2.0}};
    const auto signature = sweepColourSignature(root, orbits);
    require(signature == sweepColourSignature(root, orbits), "the signature is deterministic");
    auto moved = orbits;
    moved[1].coordinate = 2.5;
    require(signature != sweepColourSignature(root, moved), "a changed coordinate changes the signature");
    moved = orbits;
    moved.pop_back();
    require(signature != sweepColourSignature(root, moved), "a shorter orbit list changes the signature");

    SweepColourSnapshot read;
    require(!readSweepColourCache(root, signature, read), "nothing is stored yet");
    const auto snapshot = makeSnapshot();
    writeSweepColourCache(root, signature, snapshot);
    require(readSweepColourCache(root, signature, read), "a written snapshot reads back");
    require(read.colours.size() == 2 && read.modes.size() == 2, "sizes round-trip");
    const auto& a = read.colours[0];
    require(a.bands == 4 && a.shift == 1 && a.addressBase == 7 && a.labelled && a.band == 4 && a.resonance == 5 &&
            a.attractor == 6 && a.ergodic == 9 && a.lambda == -0.25f, "orbit colours round-trip");
    require(!read.colours[1].labelled && std::isnan(read.colours[1].lambda), "an unlabelled orbit keeps its NaN exponent");
    const auto& m = read.modes[0];
    require(m.name == "Address" && m.labels == snapshot.modes[0].labels && m.colors == snapshot.modes[0].colors &&
            m.legend == snapshot.modes[0].legend && m.key.size() == 2 && m.key[0].text == "oscillating" &&
            m.key[0].colors.size() == 2 && m.key[1].colors.empty(), "modes round-trip");
    require(!readSweepColourCache(root, signature + 1, read), "another signature finds nothing");

    const auto path = sweepColourCachePath(root, signature);
    const auto size = fs::file_size(path);
    fs::resize_file(path, size - 3);
    require(!readSweepColourCache(root, signature, read), "a truncated file never reads back");
    writeSweepColourCache(root, signature, snapshot);
    {   // a file of another data version is rejected
        std::fstream file(path, std::ios::in | std::ios::out | std::ios::binary);
        const std::uint64_t other = kSweepColourDataVersion + 1;
        file.write(reinterpret_cast<const char*>(&other), sizeof(other));
    }
    require(!readSweepColourCache(root, signature, read), "another data version is rejected");
    for (std::uint64_t s = 1; s <= 6; ++s) writeSweepColourCache(root, s, snapshot);
    std::size_t kept = 0;
    for (const auto& entry : fs::directory_iterator(path.parent_path())) kept += entry.path().extension() == ".bin" && std::isdigit(static_cast<unsigned char>(entry.path().filename().string()[0]));   // snapshots, not packs
    require(kept <= 4 && readSweepColourCache(root, 6, read), "old snapshots are dropped, the newest stays");
}

void testLatest() {
    SweepColourLatest latest;
    latest.snapshot = makeSnapshot();
    const SweepOrbitRef a{"k", 0, "c", 1.0}, b{"k", 1, "c", 2.0};
    require(sweepOrbitId(a) != sweepOrbitId(b), "orbits of one archive are told apart");
    latest.orbits = {sweepOrbitId(a), sweepOrbitId(b)};
    latest.coordinates = {1.0, 2.0};
    SweepColourLatest read;
    require(!readSweepColourLatest("view", read), "nothing is stored for a view yet");
    writeSweepColourLatest("view", latest);
    require(readSweepColourLatest("view", read) && read.orbits == latest.orbits && read.coordinates == latest.coordinates
            && read.snapshot.modes.size() == 2 && read.snapshot.colours[0].attractor == 6, "the latest colours round-trip");
    require(!readSweepColourLatest("other view", read), "another view has its own");
    SweepFirstFrame frame{latest.snapshot.modes[0], {"sweep-a", "sweep-b"}}, first;
    writeSweepFirstFrame("view", frame);
    require(readSweepFirstFrame("view", first) && first.curveSweeps == frame.curveSweeps && first.sweeps.labels == frame.sweeps.labels,
            "the first frame's sweeps and curves round-trip");
    auto record = std::make_shared<SweepChunkRecord>();
    record->sweepId = "s"; record->pointCount = 2; record->axisCount = 2; record->dimension = 3;
    record->orbitPoints = {4, 5}; record->orbitStarts = {0, 1}; record->orbitCoordinates = {1, 2, 3, 4}; record->sampleCounts = {7, 8};
    auto wrapped = std::make_shared<SweepChunkRecord>(*record);
    wrapped->metadata = json::Value::Object{{"value_component", 1.0}, {"wrap_period", 6.5}};
    std::vector<SweepChunkSummary> headers;
    require(!readSweepChunkSummaries("view", headers), "no headers are stored yet");
    writeSweepChunkSummaries("view", {{"a|1", record}, {"b|2", wrapped}});
    require(readSweepChunkSummaries("view", headers) && headers.size() == 2 && headers[0].identity == "a|1"
            && headers[0].record->orbitCoordinates == record->orbitCoordinates && headers[0].record->sampleCounts == record->sampleCounts
            && headers[0].record->sweepId == "s" && headers[0].record->dimension == 3 && headers[1].record->orbitStarts == record->orbitStarts
            && headers[1].record->metadata.at("wrap_period").number() == 6.5, "chunk headers round-trip");
}
}  // namespace

int main() {
    try {
        const auto base = fs::temp_directory_path() / "dynsyslab_sweep_colour_data_tests";
        fs::remove_all(base);
        fs::create_directories(base / "local");
#ifdef _WIN32
        _putenv_s("LOCALAPPDATA", (base / "local").string().c_str());   // the display cache goes to the scratch folder
#endif
        testIndex();
        testLoader(base / "root");
        testPack(base);
        testPackedIndexes(base / "root");
        testCache(base / "root");
        testLatest();
        fs::remove_all(base);
        std::cout << "sweep colour data tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << "\n";
        return 1;
    }
}
