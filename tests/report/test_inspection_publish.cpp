// Tests of the artifact publication (report/inspection_publish.hpp; SPEC §14,
// §17, §18). Failure after earlier files were written is produced by a
// deterministic wrapper around write_file_atomic that fails for one chosen
// extension; it is the only failure injection and it is not a framework. All
// files are real files in a temporary directory.

#include <algorithm>
#include <fstream>

#include <gtest/gtest.h>

#include "inspection_report_fixture.hpp"
#include "io/atomic_file.hpp"
#include "report/inspection_publish.hpp"

namespace {

using namespace report_test;
namespace fs = std::filesystem;

struct Fail : Scenario {
    Fail()
        : Scenario(cube8(), with_points(top_grid(8.0), {Vector3d(4, 4, 10), Vector3d(4.5, 4, 10)}),
                   band(1.0, 1.0), grouping(0.5, 2), generous_coverage()) {}
};

InspectionReportModel model_of(const InspectionReportInput& in) {
    InspectionReportModel m;
    EXPECT_TRUE(build_inspection_report_model(in, m).is_ok());
    return m;
}

// Fails (before writing anything) for files with the given extension.
AtomicWriteFn failing_on(const std::string& extension) {
    return [extension](const std::string& path, const std::string& label, const std::string& ext,
                       const std::function<bool(std::string&)>& next) {
        if (ext == extension) {
            return Status::error("injected failure for " + ext);
        }
        return write_file_atomic(path, label, ext, next);
    };
}

std::vector<std::string> listing(const fs::path& dir) {
    std::vector<std::string> names;
    for (const auto& e : fs::directory_iterator(dir)) names.push_back(e.path().filename().string());
    std::sort(names.begin(), names.end());
    return names;
}

TEST(InspectionPublishTest, PublishesTheCompleteSetInOrderWithTheJsonLast) {
    Fail s;
    TempDir dir("publish_ok");
    PublicationResult r;
    ASSERT_TRUE(publish_inspection_artifacts(dir.path().string(), model_of(s.input), r).is_ok());
    EXPECT_TRUE(r.complete);
    ASSERT_EQ(r.artifacts.size(), 4u);
    const char* kinds[4] = {"csv", "ply", "html", "json"};
    for (std::size_t i = 0; i < 4; ++i) {
        EXPECT_EQ(r.artifacts[i].kind, kinds[i]);
        EXPECT_EQ(r.artifacts[i].state, ArtifactState::Written);
        EXPECT_TRUE(fs::exists(r.artifacts[i].path));
    }
    EXPECT_EQ(listing(dir.path()),
              (std::vector<std::string>{"deviations.csv", "heatmap.ply", "report.html", "result.json"}));
    const bool python = have_python();
    if (python) {
        EXPECT_EQ(run_artifact_checker(dir.path()), 0);
    }
    // Content equals the serializations of the model.
    const InspectionReportModel m = model_of(s.input);
    std::string json, html;
    ASSERT_TRUE(serialize_inspection_json(m, json).is_ok());
    ASSERT_TRUE(serialize_inspection_html(m, html).is_ok());
    EXPECT_EQ(read_file(dir.path() / "result.json"), json);
    EXPECT_EQ(read_file(dir.path() / "report.html"), html);
    EXPECT_EQ(read_file(dir.path() / "deviations.csv"), m.csv_text);
    // Reported as skipped (visible in the CTest log) only after every other check ran.
    if (!python) GTEST_SKIP() << "cross-artifact checker NOT RUN: python3 is not available";
}

TEST(InspectionPublishTest, RegistrationFailurePublishesOnlyHtmlAndJson) {
    TempDir dir("publish_failure");
    PublicationResult r;
    ASSERT_TRUE(publish_inspection_artifacts(dir.path().string(), model_of(failure_input()), r).is_ok());
    EXPECT_TRUE(r.complete);
    ASSERT_EQ(r.artifacts.size(), 2u);
    EXPECT_EQ(listing(dir.path()), (std::vector<std::string>{"report.html", "result.json"}));
}

TEST(InspectionPublishTest, PublishingTwiceGivesByteIdenticalArtifacts) {
    Fail s;
    TempDir a("publish_det_a"), b("publish_det_b");
    PublicationResult r;
    ASSERT_TRUE(publish_inspection_artifacts(a.path().string(), model_of(s.input), r).is_ok());
    ASSERT_TRUE(publish_inspection_artifacts(b.path().string(), model_of(s.input), r).is_ok());
    for (const auto& name : listing(a.path())) {
        EXPECT_EQ(read_file(a.path() / name), read_file(b.path() / name)) << name;
    }
}

TEST(InspectionPublishTest, ExistingTargetsAreRefusedBeforeAnythingIsWritten) {
    Fail s;
    TempDir dir("publish_exists");
    {
        std::ofstream(dir.path() / "result.json") << "previous run";
    }
    {
        std::ofstream(dir.path() / "unrelated.txt") << "keep";
    }
    PublicationResult r;
    const Status st = publish_inspection_artifacts(dir.path().string(), model_of(s.input), r);
    EXPECT_FALSE(st.is_ok());
    EXPECT_EQ(listing(dir.path()), (std::vector<std::string>{"result.json", "unrelated.txt"}));
    EXPECT_EQ(read_file(dir.path() / "result.json"), "previous run");
    // A directory at a target is refused as well.
    fs::remove(dir.path() / "result.json");
    fs::create_directory(dir.path() / "deviations.csv");
    EXPECT_FALSE(publish_inspection_artifacts(dir.path().string(), model_of(s.input), r).is_ok());
    EXPECT_FALSE(fs::exists(dir.path() / "heatmap.ply"));
}

TEST(InspectionPublishTest, MissingDirectoryIsAnErrorAndCreatesNothing) {
    Fail s;
    TempDir dir("publish_missing");
    PublicationResult r;
    EXPECT_FALSE(publish_inspection_artifacts((dir.path() / "nope").string(), model_of(s.input), r).is_ok());
    EXPECT_FALSE(fs::exists(dir.path() / "nope"));
    EXPECT_FALSE(publish_inspection_artifacts("", model_of(s.input), r).is_ok());
}

TEST(InspectionPublishTest, FailureAfterEarlierFilesRemovesOnlyTheFilesOfThisAttempt) {
    Fail s;
    for (const char* failing : {".html", ".json"}) {
        TempDir dir("publish_partial");
        {
            std::ofstream(dir.path() / "unrelated.txt") << "keep";
        }
        PublicationResult r;
        const Status st = publish_inspection_artifacts(dir.path().string(), model_of(s.input), r,
                                                       failing_on(failing));
        EXPECT_FALSE(st.is_ok()) << failing;
        EXPECT_FALSE(r.complete);
        // The earlier artifacts were really written and then removed.
        ASSERT_EQ(r.artifacts.size(), 4u);
        const bool json_fails = std::string(failing) == ".json";
        EXPECT_EQ(r.artifacts[0].state, ArtifactState::Removed);
        EXPECT_EQ(r.artifacts[1].state, ArtifactState::Removed);
        EXPECT_EQ(r.artifacts[2].state, json_fails ? ArtifactState::Removed : ArtifactState::Failed);
        EXPECT_EQ(r.artifacts[3].state, json_fails ? ArtifactState::Failed : ArtifactState::NotAttempted);
        EXPECT_NE(r.artifacts[json_fails ? 3 : 2].message.find("injected failure"), std::string::npos);
        // Nothing but the unrelated file remains: no result.json, so the set is incomplete.
        EXPECT_EQ(listing(dir.path()), std::vector<std::string>{"unrelated.txt"});
        EXPECT_EQ(read_file(dir.path() / "unrelated.txt"), "keep");
    }
}

TEST(InspectionPublishTest, ArtifactThatCannotBeRemovedIsReportedAsOrphaned) {
    Fail s;
    TempDir dir("publish_orphan");
    // While the HTML write fails, the already written CSV is replaced by a
    // non-empty directory of the same name so that its removal must fail.
    const fs::path csv = dir.path() / "deviations.csv";
    const AtomicWriteFn writer = [&](const std::string& path, const std::string& label,
                                     const std::string& ext,
                                     const std::function<bool(std::string&)>& next) {
        if (ext == ".html") {
            fs::remove(csv);
            fs::create_directory(csv);
            std::ofstream(csv / "child") << "x";
            return Status::error("injected failure for .html");
        }
        return write_file_atomic(path, label, ext, next);
    };
    PublicationResult r;
    EXPECT_FALSE(publish_inspection_artifacts(dir.path().string(), model_of(s.input), r, writer).is_ok());
    ASSERT_EQ(r.artifacts.size(), 4u);
    EXPECT_EQ(r.artifacts[0].state, ArtifactState::Orphaned);
    EXPECT_EQ(r.artifacts[1].state, ArtifactState::Removed);
    EXPECT_EQ(r.artifacts[2].state, ArtifactState::Failed);
    EXPECT_EQ(r.artifacts[3].state, ArtifactState::NotAttempted);
    EXPECT_FALSE(r.complete);
    EXPECT_FALSE(fs::exists(dir.path() / "result.json"));  // incomplete-set marker absent
    EXPECT_TRUE(fs::exists(csv / "child"));                // not deleted: not ours any more
}

TEST(InspectionPublishTest, SerializationErrorWritesNothing) {
    Fail s;
    InspectionReportInput in = s.input;
    in.id.component_id = "bad\xff";
    TempDir dir("publish_serial");
    PublicationResult r;
    EXPECT_FALSE(publish_inspection_artifacts(dir.path().string(), model_of(in), r).is_ok());
    EXPECT_TRUE(listing(dir.path()).empty());
}

TEST(InspectionPublishTest, StateNamesAreStable) {
    EXPECT_STREQ(artifact_state_name(ArtifactState::Written), "WRITTEN");
    EXPECT_STREQ(artifact_state_name(ArtifactState::Orphaned), "ORPHANED");
}

}  // namespace
