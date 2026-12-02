// Module-boundary and ground-truth separation checks over the production
// sources (SPEC §3.2, §10.4, §12). Source-text checks are a necessary, not a
// sufficient, condition: they complement the behavioural tests and the link
// dependencies of the production libraries, and replace none of them.
//
// One table lists, per module directory, the include prefixes and the text
// tokens no file of that module may contain. The rules consolidate the checks
// formerly kept in the tolerance, report, heatmap, trimmed-ICP, benchmark,
// registration-demonstration and scan-quality tests; the inspection module
// (region, defect, coverage and verdict sources included) is covered in full.

#include <gtest/gtest.h>

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;

struct ModuleRule {
    std::vector<const char*> directories;      // relative to the source root, scanned recursively
    std::vector<const char*> banned_includes;  // substring of a line starting with #include
    std::vector<const char*> banned_text;      // substring of the whole file
    std::size_t min_files;                     // guards against an empty or moved directory
};

std::string read_text(const fs::path& p) {
    std::ifstream f(p, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
}

std::vector<fs::path> files_below(const fs::path& root, const char* relative) {
    std::vector<fs::path> files;
    const fs::path p = root / relative;
    if (fs::is_regular_file(p)) {
        files.push_back(p);
    } else if (fs::is_directory(p)) {
        for (const auto& e : fs::recursive_directory_iterator(p)) {
            if (e.is_regular_file()) files.push_back(e.path());
        }
    }
    return files;
}

void check_rule(const ModuleRule& rule) {
    const fs::path root(SCAN_TO_CAD_SOURCE_DIR);
    std::size_t scanned = 0;
    for (const char* dir : rule.directories) {
        const std::vector<fs::path> files = files_below(root, dir);
        ASSERT_FALSE(files.empty()) << dir;
        for (const fs::path& f : files) {
            const std::string text = read_text(f);
            ASSERT_FALSE(text.empty()) << f;
            ++scanned;
            std::istringstream lines(text);
            std::string line;
            while (std::getline(lines, line)) {
                if (line.rfind("#include", 0) != 0) continue;
                for (const char* banned : rule.banned_includes) {
                    EXPECT_EQ(line.find(banned), std::string::npos) << f << ": " << line;
                }
            }
            for (const char* banned : rule.banned_text) {
                EXPECT_EQ(text.find(banned), std::string::npos) << f << ": " << banned;
            }
        }
    }
    EXPECT_GE(scanned, rule.min_files);
}

// Every module of the inspection path: no simulator or validation header and
// no ground-truth record (SPEC §10.4).
const std::vector<const char*> kTruthTokens = {"T_scan_to_cad_true", "T_cad_to_scan_true",
                                               "simulation/"};

TEST(ModuleSeparation, InspectionPathModulesIncludeNoSimulatorValidationOrGroundTruth) {
    for (const char* module : {"registration", "deviation", "inspection", "report"}) {
        SCOPED_TRACE(module);
        const std::string inc = std::string("include/") + module;
        const std::string src = std::string("src/") + module;
        check_rule({{inc.c_str(), src.c_str()}, {"sim/", "validation/"}, kTruthTokens, 4});
    }
}

TEST(ModuleSeparation, DeviationInspectionAndReportIncludeNoOpen3dOrGroundTruthHeader) {
    // Open3D is reached only through adapters/ (SPEC §3.2).
    for (const char* module : {"deviation", "inspection", "report"}) {
        SCOPED_TRACE(module);
        const std::string inc = std::string("include/") + module;
        const std::string src = std::string("src/") + module;
        check_rule({{inc.c_str(), src.c_str()}, {"open3d", "ground_truth"}, {}, 4});
    }
}

TEST(ModuleSeparation, RegistrationAndAdaptersNameNoSimulationOrBenchmarkRecord) {
    check_rule({{"include/registration", "src/registration", "include/adapters", "adapters"},
                {"sim/", "validation/"},
                {"T_scan_to_cad_true", "T_cad_to_scan_true", "ground_truth.csv",
                 "simulation_manifest", "HarnessTruth", "GeneratedCase"},
                15});
}

TEST(ModuleSeparation, EstimatorSourcesIncludeNoCliOrOpen3dHeader) {
    // The registration sources (adapters excepted) reach Open3D only through adapters/.
    check_rule({{"include/registration", "src/registration"},
                {"cli/", "<open3d"},
                {"simulation/"},
                8});
}

TEST(ModuleSeparation, IcpExportNamesNoSimulatorOrGroundTruthRecord) {
    check_rule({{"include/validation/icp_export.hpp", "src/validation/icp_export.cpp"},
                {"sim/"},
                {"T_scan_to_cad_true_", "ground_truth.csv", "simulation_manifest"},
                2});
}

TEST(ModuleSeparation, ToleranceSourcesImportNoTestOpen3dAdapterOrNumericalAllowance) {
    // SPEC §12: manufacturing tolerances and numerical allowances are separate domains.
    check_rule({{"include/inspection/tolerance_band.hpp",
                 "include/inspection/tolerance_classification.hpp",
                 "src/inspection/tolerance_band.cpp", "src/inspection/tolerance_classification.cpp"},
                {"sim/", "validation/", "test", "open3d", "Open3D", "adapters/"},
                {"backend_consistency_tolerance_mm", "T_scan_to_cad_true", "T_cad_to_scan_true",
                 "simulation/", "ground_truth"},
                4});
}

}  // namespace
