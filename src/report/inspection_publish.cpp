#include "report/inspection_publish.hpp"

#include <algorithm>
#include <filesystem>
#include <system_error>

#include "io/atomic_file.hpp"
#include "io/ply_writer.hpp"
#include "report/inspection_manifest.hpp"

namespace scan_to_cad {

namespace {

constexpr std::size_t kChunkBytes = 1 << 16;

struct Pending {
    const char* kind;
    std::string name;
    const char* label;
    std::string extension;
    // Exactly one source is used.
    const std::string* text = nullptr;
    bool ply = false;
};

Status write_text(const AtomicWriteFn& writer, const std::string& path, const Pending& p) {
    std::size_t next = 0;
    const std::string& text = *p.text;
    return writer(path, p.label, p.extension, [&](std::string& chunk) {
        const std::size_t n = std::min(kChunkBytes, text.size() - next);
        chunk.assign(text, next, n);
        next += n;
        return next < text.size();
    });
}

}  // namespace

const char* artifact_state_name(ArtifactState s) {
    switch (s) {
        case ArtifactState::NotAttempted: return "NOT_ATTEMPTED";
        case ArtifactState::Written: return "WRITTEN";
        case ArtifactState::Failed: return "FAILED";
        case ArtifactState::Removed: return "REMOVED";
        case ArtifactState::Orphaned: return "ORPHANED";
    }
    return "";
}

Status publish_inspection_artifacts(const std::string& directory,
                                    const InspectionReportModel& model,
                                    PublicationResult& result, const AtomicWriteFn& writer_in) {
    namespace fs = std::filesystem;
    const AtomicWriteFn writer = writer_in ? writer_in : AtomicWriteFn(write_file_atomic);

    // 1. Content first: nothing is written when a serialization fails.
    std::string html;
    std::string json;
    Status s = serialize_inspection_html(model, html);
    if (!s.is_ok()) return s;
    s = serialize_inspection_json(model, json);
    if (!s.is_ok()) return s;

    // The manifest is validated with the other content, before any write.
    if (model.manifest_text) {
        s = validate_manifest_text(*model.manifest_text);
        if (!s.is_ok()) return s;
    }

    std::vector<Pending> plan;
    if (model.has_results) {
        plan.push_back({"csv", model.artifacts.csv, "CSV", ".csv", &model.csv_text, false});
        if (model.heatmap_available) {
            plan.push_back({"ply", model.artifacts.ply, "PLY", ".ply", nullptr, true});
        }
    }
    plan.push_back({"html", model.artifacts.html, "HTML", ".html", &html, false});
    if (model.manifest_text) {
        plan.push_back({"manifest", model.artifacts.manifest, "JSON", ".json",
                        &*model.manifest_text, false});
    }
    plan.push_back({"json", model.artifacts.json, "JSON", ".json", &json, false});

    // 2. Directory and targets.
    std::error_code ec;
    if (directory.empty() || !fs::is_directory(fs::path(directory), ec)) {
        return Status::error("publish: output directory does not exist: " + directory);
    }
    PublicationResult r;
    for (const Pending& p : plan) {
        const std::string path = (fs::path(directory) / p.name).string();
        r.artifacts.push_back({p.kind, path, ArtifactState::NotAttempted, ""});
    }
    for (const ArtifactOutcome& a : r.artifacts) {
        const fs::file_status st = fs::symlink_status(fs::path(a.path), ec);
        if (fs::exists(st) || (ec && st.type() != fs::file_type::not_found)) {
            return Status::error("publish: refusing to overwrite an existing path: " + a.path);
        }
    }

    // 3. Write in order; clean up our own files on failure.
    Status failure = Status::ok();
    std::size_t failed_at = plan.size();
    for (std::size_t i = 0; i < plan.size(); ++i) {
        ArtifactOutcome& a = r.artifacts[i];
        if (plan[i].ply) {
            // The colored point cloud of the model (the same one that produced
            // the heatmap summary) through the existing atomic PLY writer.
            s = write_ply_colored_point_cloud(a.path, model.heatmap_vertices,
                                              model.heatmap_colors);
        } else {
            s = write_text(writer, a.path, plan[i]);
        }
        if (!s.is_ok()) {
            a.state = ArtifactState::Failed;
            a.message = s.message();
            failure = s;
            failed_at = i;
            break;
        }
        a.state = ArtifactState::Written;
    }
    if (failed_at != plan.size()) {
        for (std::size_t i = 0; i < failed_at; ++i) {
            ArtifactOutcome& a = r.artifacts[i];
            std::error_code rm_ec;
            const bool removed = fs::remove(fs::path(a.path), rm_ec);
            if (removed && !rm_ec) {
                a.state = ArtifactState::Removed;
            } else {
                a.state = ArtifactState::Orphaned;
                a.message = rm_ec ? rm_ec.message() : "file could not be removed";
            }
        }
        r.complete = false;
        result = std::move(r);
        return Status::error("publish: " + failure.message());
    }
    r.complete = true;
    result = std::move(r);
    return Status::ok();
}

}  // namespace scan_to_cad
