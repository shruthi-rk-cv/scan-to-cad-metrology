// Focused tests of the registration-induced metrology experiments
// (docs/registration_metrology_validation.md). Numerical-domain bounds only
// (SPEC §12, §15.1); no manufacturing-tolerance constant is shared with them.
#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <set>

#include <Eigen/Geometry>

#include "validation/registration_metrology_experiments.hpp"

using namespace scan_to_cad;
using namespace scan_to_cad::validation;

namespace {

constexpr double kEps = 2.220446049250313e-16;
// c eps s with c = 100 (SPEC §15.1) and s = 100 mm (largest coordinate scale of
// the fixtures and transforms used below).
constexpr double kBound = 100.0 * kEps * 100.0;

const ExperimentContext& box() {
    static ExperimentContext ctx;
    static bool built = false;
    if (!built) {
        const Status s = ctx.build(std::string(SCAN_TO_CAD_FIXTURE_DIR) + "/package_box_40x25x10.stl");
        EXPECT_TRUE(s.is_ok()) << s.message();
        built = true;
    }
    return ctx;
}

using ColumnMap = std::map<std::string, std::string>;
ColumnMap to_map(const Row& r) {
    ColumnMap m;
    for (const auto& kv : r) m[kv.first] = kv.second;
    return m;
}
double val(const ColumnMap& m, const std::string& k) { return std::stod(m.at(k)); }

}  // namespace

TEST(MetrologyTransforms, RotationCentreRepresentationIdentity) {
    // DeltaT(p) = R (p - c) + c + dt is the same motion as the one about c'
    // with dt' = dt + (R - I)(c' - c).
    Perturbation p;
    p.id = "t";
    p.axis = Eigen::Vector3d(1.0, 2.0, -0.5).normalized();
    p.angle_rad = 0.37;
    p.centre_mm = Eigen::Vector3d(20.0, 12.5, 5.0);
    p.translation_mm = Eigen::Vector3d(0.3, -0.2, 0.1);
    RigidTransform a;
    ASSERT_TRUE(perturbation_transform(p, a).is_ok());

    Perturbation q = p;
    q.centre_mm = Eigen::Vector3d(-7.0, 40.0, 31.0);
    q.translation_mm = equivalent_translation(a.rotation(), p.translation_mm, p.centre_mm, q.centre_mm);
    RigidTransform b;
    ASSERT_TRUE(perturbation_transform(q, b).is_ok());
    for (const Eigen::Vector3d& x : {Eigen::Vector3d(0, 0, 0), Eigen::Vector3d(40, 25, 10),
                                     Eigen::Vector3d(-13.0, 8.0, 99.0)}) {
        EXPECT_LT((a.apply(x) - b.apply(x)).norm(), kBound);
    }
    // The opposite sign of the (R - I) term is a different transform.
    q.translation_mm = p.translation_mm - (a.rotation() - Eigen::Matrix3d::Identity()) *
                                              (q.centre_mm - p.centre_mm);
    RigidTransform wrong;
    ASSERT_TRUE(perturbation_transform(q, wrong).is_ok());
    EXPECT_GT((a.apply(Eigen::Vector3d(40, 25, 10)) - wrong.apply(Eigen::Vector3d(40, 25, 10))).norm(), 1e-3);
    // The fixed point of a pure rotation is its centre.
    Perturbation pure = p;
    pure.translation_mm.setZero();
    RigidTransform r;
    ASSERT_TRUE(perturbation_transform(pure, r).is_ok());
    EXPECT_LT((r.apply(pure.centre_mm) - pure.centre_mm).norm(), kBound);
}

TEST(MetrologyTransforms, LeftPerturbationAndFirstOrderDisplacement) {
    const auto alignment_set = alignment_perturbations();  // owned copy: p10 refers into it
    const Perturbation& p10 = alignment_set[9];            // P10: y 1 deg about the CAD origin
    ASSERT_EQ(p10.id, "P10");
    RigidTransform delta, T_true, T_est;
    ASSERT_TRUE(perturbation_transform(p10, delta).is_ok());
    Eigen::Matrix3d R = Eigen::AngleAxisd(0.5, Eigen::Vector3d(0, 0, 1)).toRotationMatrix();
    ASSERT_TRUE(RigidTransform::from_rotation_translation(R, Eigen::Vector3d(5, -3, 7), 1e-12, T_true).is_ok());
    T_est = estimated_alignment(delta, T_true);
    const Eigen::Vector3d scan_pt(3.0, 4.0, 5.0);
    // Left perturbation: p_est = DeltaT(p_true) with p_true = T_true p_scan.
    EXPECT_LT((T_est.apply(scan_pt) - delta.apply(T_true.apply(scan_pt))).norm(), kBound);
    // |exact - first order| <= theta^2 |p - c| / 2 for the rotation.
    for (const Eigen::Vector3d& x : {Eigen::Vector3d(40, 25, 10), Eigen::Vector3d(10, 12.5, 10)}) {
        const Eigen::Vector3d exact = delta.apply(x) - x;
        const Eigen::Vector3d first = first_order_displacement(p10, x);
        EXPECT_LE((exact - first).norm(), 0.5 * p10.angle_rad * p10.angle_rad * (x - p10.centre_mm).norm() + kBound);
    }
}

TEST(MetrologyExperiments, ApprovedMatrixCounts) {
    EXPECT_EQ(alignment_perturbations().size(), 12u);
    EXPECT_EQ(defect_perturbation_ids().size(), 6u);
    std::set<std::string> ids;
    for (const Perturbation& p : alignment_perturbations()) ids.insert(p.id);
    EXPECT_EQ(ids.size(), 12u);
    for (const std::string& id : defect_perturbation_ids()) EXPECT_TRUE(ids.count(id)) << id;
    EXPECT_EQ(alignment_conditions().size(), 3u);
    EXPECT_EQ(absorption_conditions().size(), 6u);
}

TEST(MetrologyExperiments, AlignmentScanInvariants) {
    std::vector<Row> rows;
    ASSERT_TRUE(run_alignment_scan(box(), alignment_conditions()[0], 1, rows).is_ok());
    ASSERT_EQ(rows.size(), 13u);  // reference plus twelve perturbations
    std::string csv;
    ASSERT_TRUE(serialize_rows_csv(rows, csv).is_ok());  // one schema
    EXPECT_EQ(csv.find("nan"), std::string::npos);
    EXPECT_EQ(csv.find("inf"), std::string::npos);

    const ColumnMap ref = to_map(rows[0]);
    EXPECT_EQ(ref.at("variant"), "P00");
    EXPECT_EQ(val(ref, "disp_exact_max"), 0.0);          // identical alignment: no change
    EXPECT_EQ(ref.at("verdict_changed"), "0");
    EXPECT_EQ(val(ref, "cls_all_in_out"), 0.0);
    EXPECT_EQ(val(ref, "cls_all_out_in"), 0.0);

    for (const Row& r : rows) {
        const ColumnMap m = to_map(r);
        // Feature populations partition the valid pairs.
        EXPECT_EQ(val(m, "feat_face_interior") + val(m, "feat_edge_corner") +
                      val(m, "feat_ambiguous") + val(m, "feat_face_changed"),
                  val(m, "n_pairs_valid"));
        // Classification table plus unresolved pairs equals the population.
        EXPECT_EQ(val(m, "cls_all_in_in") + val(m, "cls_all_in_out") + val(m, "cls_all_out_in") +
                      val(m, "cls_all_out_out") + val(m, "cls_all_unresolved"),
                  val(m, "n_points"));
        // The classifier agrees with the analytic classification of the observed point.
        EXPECT_EQ(val(m, "m1_misclassified"), 0.0) << m.at("variant");
        // On face interiors the actual distance change is the normal displacement.
        if (val(m, "face_sd_minus_normal_n") > 0) EXPECT_LT(val(m, "face_sd_minus_normal_max"), 1e-9);
        if (val(m, "face_pipeline_minus_normal_n") > 0) EXPECT_LT(val(m, "face_pipeline_minus_normal_max"), 1e-9);
        // Translations: exact and first-order displacement coincide.
        if (m.at("variant") == "P02") {
            EXPECT_NEAR(val(m, "disp_exact_max"), 0.15, 1e-12);
            EXPECT_LT(val(m, "disp_first_order_resid_max"), 1e-12);
        }
    }
}

TEST(MetrologyExperiments, AttenuationDefinitionAndUnclippedValues) {
    std::vector<Row> rows;
    ASSERT_TRUE(run_alignment_scan(box(), alignment_conditions()[2], 1, rows).is_ok());
    ASSERT_EQ(rows.size(), 7u);  // reference plus six perturbations
    bool saw_attenuation = false, saw_amplification = false;
    for (const Row& r : rows) {
        const ColumnMap m = to_map(r);
        const double pt = val(m, "peak_true"), pe = val(m, "peak_est");
        ASSERT_GT(pt, 0.0);
        EXPECT_NEAR(val(m, "atten_peak"), 1.0 - pe / pt, 1e-12);
        if (m.at("variant") == "P00") EXPECT_EQ(val(m, "atten_peak"), 0.0);
        saw_attenuation = saw_attenuation || val(m, "atten_peak") > 0.0;
        saw_amplification = saw_amplification || val(m, "atten_peak") < 0.0;
    }
    // +/- z translations act in opposite directions on the same bump.
    EXPECT_TRUE(saw_attenuation);
    EXPECT_TRUE(saw_amplification);
}

TEST(MetrologyExperiments, AutomaticAttemptFailureAccounting) {
    static AutoContexts ctxs;
    ASSERT_TRUE(ctxs.build(SCAN_TO_CAD_FIXTURE_DIR).is_ok());
    Row row, timing;
    ASSERT_TRUE(run_auto_attempt(ctxs, 0, 1, 1, row, timing).is_ok());
    const ColumnMap m = to_map(row);
    EXPECT_EQ(m.at("attempted"), "1");
    // The true-alignment reference is always computed and is labelled as such.
    EXPECT_NE(m.at("ref_verdict"), "NA");
    if (m.at("accepted") == "0") {
        // A rejected attempt carries no pose label, downstream measurement or verdict.
        EXPECT_EQ(m.at("pose_label"), "NA");
        EXPECT_EQ(m.at("verdict"), "NA");
        EXPECT_EQ(m.at("regions"), "NA");
        EXPECT_NE(m.at("failed_component"), "None");
    } else {
        EXPECT_NE(m.at("pose_label"), "NA");
        EXPECT_NE(m.at("verdict"), "NA");
        EXPECT_EQ(m.at("failed_component"), "None");
    }
}
