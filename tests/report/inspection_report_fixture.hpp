#ifndef SCAN_TO_CAD_TESTS_REPORT_INSPECTION_REPORT_FIXTURE_HPP
#define SCAN_TO_CAD_TESTS_REPORT_INSPECTION_REPORT_FIXTURE_HPP

// Fixtures of the inspection report tests: the 8 mm cube pipeline of
// tests/inspection/inspection_fixture.hpp (dyadic points, exact distances, no
// RNG beyond the seeded reference sampler) with a complete report input.
// Manufacturing limits, cluster radii and support radii are defined by the
// individual tests (SPEC §12); nothing here is a production default.

#include <unistd.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "../inspection/inspection_fixture.hpp"
#include "report/inspection_report.hpp"

namespace report_test {

using namespace inspection_test;

// Owns the pipeline and result; non-copyable because the input points at them.
struct Scenario {
    Pipeline pipe;
    DefectGroupingParameters grouping_;
    CoverageParameters coverage_;
    std::optional<InspectionRegion> region_;
    InspectionResult result;
    DeviationExportInput export_in;
    InspectionReportInput input;

    Scenario(const TriangleMesh& mesh, std::vector<Vector3d> pts, const ToleranceBand& b,
             const DefectGroupingParameters& g, const CoverageParameters& c,
             std::optional<InspectionRegion> region = std::nullopt)
        : pipe(mesh, std::move(pts), b),
          grouping_(g),
          coverage_(c),
          region_(region),
          export_in{pipe.m.scan, pipe.m.T, pipe.m.mesh, pipe.m.u, pipe.m.g, pipe.m.decision,
                    PointSource::Synthetic} {
        const InspectionInputs in = pipe.inputs(g, c, region);
        EXPECT_TRUE(run_inspection(RegistrationGate::Succeeded, &in, result).is_ok());
        input.id = {"cube-8mm", "scan-1", "cube8.stl"};
        input.registration.succeeded = true;
        input.registration.source = RegistrationSource::SuppliedAlignment;
        input.registration.component_outcome = "SUPPLIED_IDENTITY_ALIGNMENT";
        input.registration.T_scan_to_cad_est = pipe.m.T;
        input.band = b;
        input.region = region;
        input.grouping = g;
        input.coverage = c;
        input.heatmap = HeatmapConfig{0.5};
        input.artifacts = {"deviations.csv", "heatmap.ply", "report.html", "result.json"};
        input.export_input = &export_in;
        input.classification = &pipe.cls;
        input.result = &result;
    }
    Scenario(const Scenario&) = delete;
    Scenario& operator=(const Scenario&) = delete;
};

inline std::vector<Vector3d> with_points(std::vector<Vector3d> a, const std::vector<Vector3d>& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

// Registration-failure input: configuration only, no measurement pointers.
inline InspectionReportInput failure_input() {
    InspectionReportInput in;
    in.id = {"cube-8mm", "scan-1", "cube8.stl"};
    in.registration.succeeded = false;
    in.registration.component_outcome = "HARNESS_SUPPLIED_FAILED_GATE";
    in.registration.failed_component = "HARNESS";
    in.registration.message = "harness-supplied failed gate";
    in.band = band(0.25, 0.5);
    in.region = box(Vector3d(0, 0, 4), Vector3d(8, 8, 8));
    in.grouping = grouping(0.5, 2);
    in.coverage = generous_coverage();
    in.heatmap = HeatmapConfig{0.5};
    in.artifacts = {"unused.csv", "unused.ply", "report.html", "result.json"};
    return in;
}

inline std::string read_file(const std::filesystem::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

class TempDir {
public:
    explicit TempDir(const std::string& name)
        : path_(std::filesystem::temp_directory_path() / ("scan_to_cad_" + name)) {
        std::filesystem::remove_all(path_);
        std::filesystem::create_directories(path_);
    }
    ~TempDir() { std::filesystem::remove_all(path_); }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
    [[nodiscard]] const std::filesystem::path& path() const { return path_; }

private:
    std::filesystem::path path_;
};

inline bool have_python() { return std::system("python3 -I -c pass >/dev/null 2>&1") == 0; }

// Runs the stdlib cross-artifact checker on a published directory. Returns the
// exit status (0 = every check passed).
inline int run_artifact_checker(const std::filesystem::path& dir) {
    const std::string cmd = std::string("python3 -I ") + SCAN_TO_CAD_SOURCE_DIR +
                            "/scripts/check_inspection_artifacts.py '" + dir.string() + "'";
    return std::system(cmd.c_str());
}

}  // namespace report_test

#endif  // SCAN_TO_CAD_TESTS_REPORT_INSPECTION_REPORT_FIXTURE_HPP
