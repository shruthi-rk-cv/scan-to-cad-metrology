#include "report/deviation_csv.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <string>

#include "io/atomic_file.hpp"

namespace scan_to_cad {

namespace {

constexpr std::size_t kChunkBytes = 1 << 16;

const char* const kHeader =
    "index,point_source,x_scan,y_scan,z_scan,x_cad_aligned,y_cad_aligned,"
    "z_cad_aligned,cad_face,signed_dev_mm,abs_dev_mm,in_tolerance,"
    "deviation_mode,point_disposition,measurement_status,x_cad_closest,"
    "y_cad_closest,z_cad_closest,sign_state,sign_ambiguity,"
    "normal_projected_dev_mm,normal_source,normal_projected_sign_reliable\n";

// Fixed notation, shortest round-trip digits, at least nine decimals.
void put_real(std::string& out, double v) {
    if (v == 0.0) {
        v = 0.0;  // drops the sign of a negative zero
    }
    std::array<char, 512> buf{};
    const auto r = std::to_chars(buf.data(), buf.data() + buf.size(), v,
                                 std::chars_format::fixed);
    std::string text(buf.data(), r.ptr);
    const std::size_t dot = text.find('.');
    std::size_t decimals = 0;
    if (dot == std::string::npos) {
        text.push_back('.');
    } else {
        decimals = text.size() - dot - 1;
    }
    if (decimals < 9) {
        text.append(9 - decimals, '0');
    }
    out += text;
}

// Appends ",<value>" for a real, or "," when unavailable.
void field_real(std::string& out, const double* v) {
    out.push_back(',');
    if (v != nullptr) {
        put_real(out, *v);
    }
}

void field_text(std::string& out, const char* text) {
    out.push_back(',');
    out += text;
}

const char* sign_state_name(SignState s) {
    switch (s) {
        case SignState::NotAttempted: return "NOT_ATTEMPTED";
        case SignState::NoUnsignedMeasurement: return "NO_UNSIGNED_MEASUREMENT";
        case SignState::Determined: return "DETERMINED";
        case SignState::Ambiguous: return "AMBIGUOUS";
    }
    return "";
}

const char* ambiguity_name(SignAmbiguity a) {
    switch (a) {
        case SignAmbiguity::None: return "";
        case SignAmbiguity::WithinFloat32Band: return "WITHIN_FLOAT32_BAND";
        case SignAmbiguity::ReferenceNormalUndefined: return "REFERENCE_NORMAL_UNDEFINED";
        case SignAmbiguity::DotProductNotDetermined: return "DOT_PRODUCT_NOT_DETERMINED";
    }
    return "";
}

const char* normal_source_name(NormalSource s) {
    switch (s) {
        case NormalSource::Face: return "FACE";
        case NormalSource::Edge: return "EDGE";
        case NormalSource::Vertex: return "VERTEX";
    }
    return "";
}

void append_row(std::string& out, const DeviationExportInput& in, std::size_t i) {
    const PointDeviation& u = in.unsigned_result.points[i];
    const PointSignedDeviation& g = in.signed_result.points[i];
    const Eigen::Vector3d p = in.scan_mm.point_mm(i);
    const bool finite = in.scan_mm.is_finite(i);
    Eigen::Vector3d aligned = Eigen::Vector3d::Zero();
    bool aligned_finite = false;
    if (finite) {
        aligned = in.T_scan_to_cad.apply(p);
        aligned_finite = aligned.allFinite();
    }

    out += std::to_string(i);
    field_text(out, in.point_source == PointSource::Real ? "REAL" : "SYNTHETIC");
    for (int k = 0; k < 3; ++k) {
        field_real(out, finite ? &p[k] : nullptr);
    }
    for (int k = 0; k < 3; ++k) {
        field_real(out, aligned_finite ? &aligned[k] : nullptr);
    }
    out.push_back(',');
    if (u.is_valid()) {
        out += std::to_string(u.measurement->face);
    }
    field_real(out, g.signed_measurement ? &g.signed_measurement->signed_distance_mm
                                         : nullptr);
    field_real(out, u.is_valid() ? &u.measurement->distance_mm : nullptr);
    // in_tolerance: the classification, when inspection results are attached;
    // empty for Indeterminate and Unavailable points and without a context.
    out.push_back(',');
    if (in.inspection != nullptr) {
        const std::optional<bool> tol = in.inspection->classification.points[i].in_tolerance();
        if (tol.has_value()) {
            out += *tol ? "true" : "false";
        }
    }
    field_text(out, in.decision.mode == DeviationMode::Signed ? "SIGNED"
                                                              : "UNSIGNED_FALLBACK");
    if (in.inspection != nullptr) {
        switch (in.inspection->population.dispositions[i]) {
            case PointDisposition::ExcludedNonFinite:
                field_text(out, "EXCLUDED_NON_FINITE");
                break;
            case PointDisposition::ExcludedOutsideRoi:
                field_text(out, "EXCLUDED_OUTSIDE_ROI");
                break;
            case PointDisposition::Evaluated:
                field_text(out, "EVALUATED");
                break;
        }
    } else {
        field_text(out, finite ? "EVALUATED" : "EXCLUDED_NON_FINITE");
    }
    field_text(out, !finite ? "NOT_EVALUATED"
                            : (u.is_valid() ? "VALID" : "QUERY_FAILED"));
    for (int k = 0; k < 3; ++k) {
        field_real(out, u.is_valid() ? &u.measurement->closest_cad_mm[k] : nullptr);
    }
    field_text(out, sign_state_name(g.sign_state));
    field_text(out, ambiguity_name(g.ambiguity));
    field_real(out, g.normal_projected ? &g.normal_projected->value_mm : nullptr);
    field_text(out, g.normal_projected ? normal_source_name(g.normal_projected->source) : "");
    field_text(out, !g.normal_projected
                        ? ""
                        : (g.sign_state == SignState::Determined ? "true" : "false"));
    out.push_back('\n');
}

}  // namespace

Status serialize_deviation_csv(const DeviationExportInput& input,
                               std::string& csv_out) {
    RecordLedger ledger;
    const Status v = validate_deviation_export_input(input, ledger);
    if (!v.is_ok()) {
        return v;
    }
    std::string csv = kHeader;
    for (std::size_t i = 0; i < ledger.input_points; ++i) {
        append_row(csv, input, i);
    }
    // No NaN or Inf may be written (SPEC §17); numbers are finite by
    // construction, this is a last structural guard.
    if (csv.find("nan") != std::string::npos || csv.find("inf") != std::string::npos) {
        return Status::error("deviation CSV: a non-finite value was produced");
    }
    csv_out = std::move(csv);
    return Status::ok();
}

Status write_deviation_csv(const std::string& path,
                           const DeviationExportInput& input) {
    std::string csv;
    const Status s = serialize_deviation_csv(input, csv);
    if (!s.is_ok()) {
        return s;
    }
    std::size_t next = 0;
    return write_file_atomic(path, "CSV", ".csv", [&](std::string& chunk) {
        const std::size_t n = std::min(kChunkBytes, csv.size() - next);
        chunk.assign(csv, next, n);
        next += n;
        return next < csv.size();
    });
}

}  // namespace scan_to_cad
