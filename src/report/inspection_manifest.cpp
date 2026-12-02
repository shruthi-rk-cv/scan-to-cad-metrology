#include "report/inspection_manifest.hpp"

#include "io/json_reader.hpp"
#include "report/json_writer.hpp"

namespace scan_to_cad {

namespace {

const char* check_name(CheckResult r) {
    switch (r) {
        case CheckResult::Pass: return "PASS";
        case CheckResult::Fail: return "FAIL";
        case CheckResult::NotEvaluated: return "NOT_EVALUATED";
    }
    return "";
}

void write_file(JsonWriter& w, const char* key, const InputFileRecord& f) {
    w.begin_object(key);
    w.field_string("file_name", f.file_name);
    w.field_u64("size_bytes", f.size_bytes);
    w.field_string("sha256", f.sha256);
    w.end_object();
}

}  // namespace

Status serialize_inspection_manifest(const InspectionManifestInput& in, std::string& out) {
    for (const InputFileRecord* f : {&in.inputs.cad, &in.inputs.scan, &in.inputs.config}) {
        if (f->sha256.size() != 64 || f->file_name.empty()) {
            return Status::error("manifest: malformed input identity");
        }
    }
    if (in.scan_source_declared != "REAL" && in.scan_source_declared != "SYNTHETIC") {
        return Status::error("manifest: scan source must be REAL or SYNTHETIC");
    }
    JsonWriter w;
    w.begin_object();
    w.field_u64("schema_version", 1);
    w.begin_object("inputs");
    write_file(w, "cad", in.inputs.cad);
    write_file(w, "scan", in.inputs.scan);
    write_file(w, "config", in.inputs.config);
    w.field_string("hash_algorithm", "SHA-256");
    w.field_bool("rechecked_before_publication", in.inputs_rechecked_before_publication);
    w.field_string("snapshot_note",
                   "the recheck detects a change of an input file during the run; it is not an "
                   "immutable snapshot and does not exclude every concurrent modification");
    w.end_object();

    w.begin_object("command");
    w.field_string("path_policy", "BASENAME_ONLY");
    w.field_string("note", "path-valued arguments are normalized to base names; not verbatim argv");
    w.field_string_array("arguments", in.command_line);
    w.end_object();

    w.begin_object("scan_source");
    w.field_string("declared", in.scan_source_declared);
    w.field_null("generation_seed");
    w.field_string("generation_seed_status", "NOT_DECLARED");
    w.end_object();

    w.begin_object("seeds");
    for (const auto& s : in.seeds) w.field_u64(s.first.c_str(), s.second);
    w.end_object();

    w.begin_object("deviation_mode");
    w.field_string("mode", in.deviation_mode.mode == DeviationMode::Signed ? "SIGNED"
                                                                           : "UNSIGNED_FALLBACK");
    w.field_string_array("reasons", in.deviation_mode.reasons);
    w.field_bool("topology_prerequisites_met", in.deviation_mode.topology_prerequisites_met);
    w.field_string("sign_verification", check_name(in.deviation_mode.sign_verification));
    w.end_object();

    w.begin_object("software");
    w.field_string("project", in.software.project);
    w.field_string("open3d", in.software.open3d);
    w.field_string("eigen", in.software.eigen);
    w.field_string("compiler", in.software.compiler);
    if (in.software.build_type.empty()) {
        w.field_null("build_type");
        w.field_string("build_type_status", "NOT_SPECIFIED_BY_BUILD");
    } else {
        w.field_string("build_type", in.software.build_type);
    }
    w.field_string("cxx_standard", in.software.cxx_standard);
    w.end_object();

    w.begin_object("threads");
    w.field_optional_string("omp_num_threads_environment", in.omp_num_threads_env);
    w.field_string("note",
                   "the environment setting only; it does not prove that every dependency "
                   "executed single-threaded");
    w.end_object();

    w.begin_object("determinism");
    w.field_string("expectation",
                   "SPEC 14: repeatable within numerical tolerance for identical inputs, "
                   "configuration, seeds and build; byte-identical output is expected only under "
                   "controlled single-thread conditions and is verified, not guaranteed");
    w.end_object();
    w.end_object();

    if (!w.ok()) return Status::error("manifest: " + w.error());
    out = w.finish();
    return Status::ok();
}

Status validate_manifest_text(const std::string& text) {
    JsonValue v;
    Status s = parse_json(text, v);
    if (!s.is_ok()) return Status::error("manifest: not valid JSON: " + s.message());
    if (v.type != JsonValue::Type::Object) return Status::error("manifest: not an object");
    const JsonValue* sv = v.find("schema_version");
    std::uint64_t ver = 0;
    if (sv == nullptr || !json_as_u64(*sv, ver) || ver != 1) {
        return Status::error("manifest: schema_version must be 1");
    }
    const JsonValue* in = v.find("inputs");
    if (in == nullptr || in->type != JsonValue::Type::Object) {
        return Status::error("manifest: missing inputs");
    }
    for (const char* k : {"cad", "scan", "config"}) {
        const JsonValue* f = in->find(k);
        const JsonValue* h = f ? f->find("sha256") : nullptr;
        if (h == nullptr || h->type != JsonValue::Type::String || h->text.size() != 64) {
            return Status::error(std::string("manifest: missing input hash for ") + k);
        }
    }
    return Status::ok();
}

}  // namespace scan_to_cad
