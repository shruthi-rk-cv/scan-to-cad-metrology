// Unit tests for the seeded RNG wrapper (SPEC §6.1, §13, §14, §15.1). All
// seeds are fixed literals; std::random_device is not used and nothing depends
// on wall-clock time.
//
// Exactness. The raw engine, uniform_01() and the draw counts are fully
// determined by the C++ standard and the definitions in rng.hpp, and are
// compared exactly. normal() uses std::log, so Gaussian values are checked
// against an in-test reference of the same algorithm with a few-ulp
// comparison and against statistical bounds, never against hard-coded
// Gaussian golden values.
//
// Statistical fixtures (N = kStatN draws, fixed seed). The bound on each
// sample moment is 5 standard errors of the estimator for the ideal
// distribution. Observed residuals were recorded with the project toolchain;
// the safety factor is bound / observed residual.
//
//   fixture                  moment   std. error  bound      observed   factor
//   uniform_01, seed 12345   mean     9.13e-4     4.56e-3    6.87e-4    6.6
//                            variance 2.36e-4     1.18e-3    3.03e-4    3.9
//   uniform(-3,5), seed 2    mean     7.30e-3     3.65e-2    1.63e-3    22
//                            variance 1.51e-2     7.54e-2    1.16e-2    6.5
//   normal(0,1), seed 3      mean     3.16e-3     1.58e-2    6.34e-4    25
//                            variance 4.47e-3     2.24e-2    7.98e-3    2.8
//   normal(10,2.5), seed 4   mean     7.91e-3     3.95e-2    1.10e-2    3.6
//                            variance 2.80e-2     1.40e-1    1.15e-2    12
//
// Standard errors: uniform on width w has mean SE w*sqrt(1/(12N)) and variance
// SE w^2*sqrt((1/80 - 1/144)/N); normal with deviation s has mean SE s/sqrt(N)
// and variance SE s^2*sqrt(2/N). These are numerical-test bounds only and are
// unrelated to any manufacturing tolerance (SPEC §12).

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <string>

#include <gtest/gtest.h>

#include "core/rng.hpp"

using scan_to_cad::SeededRng;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kSentinel = 123456.789;
constexpr int kStatN = 100000;

// Fails unless both generators produce the same next raw outputs. The
// arguments are copies, so the caller's generators are not advanced.
void ExpectSameEngineState(SeededRng a, SeededRng b) {
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(a.next_u64(), b.next_u64());
    }
}

double DrawUniform(SeededRng& r, double lo, double hi) {
    double x = kSentinel;
    EXPECT_TRUE(r.uniform(lo, hi, x).is_ok());
    return x;
}

double DrawNormal(SeededRng& r, double mean, double sigma) {
    double x = kSentinel;
    EXPECT_TRUE(r.normal(mean, sigma, x).is_ok());
    return x;
}

// Independent restatement of the documented Marsaglia polar algorithm,
// built only on uniform_01().
double ReferencePolar(SeededRng& r) {
    double u = 0.0;
    double s = 0.0;
    do {
        u = 2.0 * r.uniform_01() - 1.0;
        const double v = 2.0 * r.uniform_01() - 1.0;
        s = u * u + v * v;
    } while (s == 0.0 || s >= 1.0);
    return u * std::sqrt(-2.0 * std::log(s) / s);
}

struct Moments {
    double mean;
    double variance;
};

template <typename Draw>
Moments SampleMoments(Draw draw) {
    double sum = 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < kStatN; ++i) {
        const double x = draw();
        sum += x;
        sum_sq += x * x;
    }
    const double mean = sum / kStatN;
    return {mean, sum_sq / kStatN - mean * mean};
}

}  // namespace

// ---- Construction and accessors ------------------------------------------

TEST(SeededRng, SeedAndEngineIdentifier) {
    SeededRng r(42);
    EXPECT_EQ(r.seed(), 42u);
    EXPECT_EQ(std::string(SeededRng::engine_id()), "std::mt19937_64");
    for (int i = 0; i < 10; ++i) {
        (void)r.next_u64();
    }
    EXPECT_EQ(r.seed(), 42u);  // unaffected by draws

    const std::uint64_t max_seed = std::numeric_limits<std::uint64_t>::max();
    EXPECT_EQ(SeededRng(0).seed(), 0u);
    EXPECT_EQ(SeededRng(max_seed).seed(), max_seed);
}

// ---- Raw engine ----------------------------------------------------------

TEST(SeededRng, KnownAnswerEngineSequence) {
    // Seed 5489 is the default seed of std::mt19937_64. The 10000th output is
    // the value mandated by the C++ standard ([rand.predef]); the first output
    // is the value observed from the standard library and is recorded as a
    // regression value.
    SeededRng r(5489);
    std::uint64_t value = 0;
    for (int i = 1; i <= 10000; ++i) {
        value = r.next_u64();
        if (i == 1) {
            EXPECT_EQ(value, 14514284786278117030ULL);
        }
    }
    EXPECT_EQ(value, 9981545732273789042ULL);
}

TEST(SeededRng, MatchesDirectlySeededStandardEngine) {
    const std::uint64_t seed = 123456789ULL;
    SeededRng r(seed);
    std::mt19937_64 reference(seed);
    for (int i = 0; i < 100; ++i) {
        EXPECT_EQ(r.next_u64(), reference());
    }
}

TEST(SeededRng, SameSeedReproducesSequence) {
    SeededRng a(2024);
    SeededRng b(2024);
    for (int i = 0; i < 1000; ++i) {
        EXPECT_EQ(a.next_u64(), b.next_u64());
    }
}

TEST(SeededRng, DifferentSeedsGiveDifferentSequences) {
    SeededRng a(1);
    SeededRng b(2);
    int differing = 0;
    for (int i = 0; i < 16; ++i) {
        if (a.next_u64() != b.next_u64()) {
            ++differing;
        }
    }
    EXPECT_EQ(differing, 16);
}

TEST(SeededRng, CopyContinuesStateIndependently) {
    SeededRng a(7);
    for (int i = 0; i < 5; ++i) {
        (void)a.next_u64();
    }
    SeededRng b = a;
    EXPECT_EQ(b.seed(), 7u);
    const SeededRng a_snapshot = a;
    for (int i = 0; i < 3; ++i) {
        (void)b.next_u64();  // advancing the copy must not affect the original
    }
    ExpectSameEngineState(a, a_snapshot);

    SeededRng c = a;
    for (int i = 0; i < 20; ++i) {
        EXPECT_EQ(a.next_u64(), c.next_u64());
    }
}

// ---- uniform_01 ----------------------------------------------------------

TEST(SeededRng, Uniform01RangeAndGrid) {
    const double two53 = std::ldexp(1.0, 53);
    SeededRng r(11);
    for (int i = 0; i < 10000; ++i) {
        const double x = r.uniform_01();
        ASSERT_GE(x, 0.0);
        ASSERT_LT(x, 1.0);
        const double scaled = x * two53;  // exact: power-of-two scaling
        EXPECT_EQ(scaled, std::floor(scaled));
    }
    // Largest possible value, from the largest 53-bit integer, is below 1.
    EXPECT_LT((two53 - 1.0) * std::ldexp(1.0, -53), 1.0);
}

TEST(SeededRng, Uniform01ExactBitMapping) {
    SeededRng a(99);
    SeededRng b(99);
    for (int i = 0; i < 1000; ++i) {
        const std::uint64_t raw = b.next_u64();
        const double expected =
            static_cast<double>(raw >> 11) * std::ldexp(1.0, -53);
        EXPECT_EQ(a.uniform_01(), expected);
    }
}

TEST(SeededRng, Uniform01ConsumesExactlyOneDraw) {
    SeededRng a(5);
    SeededRng b(5);
    for (int i = 0; i < 50; ++i) {
        (void)a.uniform_01();
        (void)b.next_u64();
    }
    ExpectSameEngineState(a, b);
}

// ---- uniform -------------------------------------------------------------

TEST(SeededRng, UniformMatchesConvexFormulaAndConsumesOneDraw) {
    const double lo = -3.0;
    const double hi = 5.0;
    SeededRng a(21);
    SeededRng b(21);
    for (int i = 0; i < 1000; ++i) {
        const double u = b.uniform_01();
        const double x = DrawUniform(a, lo, hi);
        EXPECT_DOUBLE_EQ(x, lo * (1.0 - u) + hi * u);
        EXPECT_GE(x, lo);
        EXPECT_LE(x, hi);
    }
    ExpectSameEngineState(a, b);
}

TEST(SeededRng, UniformEqualBoundsReturnsBoundWithoutConsumingState) {
    const double values[] = {0.0, 1.5, -7.25, DBL_MAX, -DBL_MAX};
    for (double v : values) {
        SeededRng r(31);
        const SeededRng before = r;
        double out = kSentinel;
        ASSERT_TRUE(r.uniform(v, v, out).is_ok());
        EXPECT_EQ(out, v);
        ExpectSameEngineState(r, before);
    }
}

TEST(SeededRng, UniformExtremeFiniteBoundsStayFiniteAndInRange) {
    struct Bounds {
        double lo;
        double hi;
    };
    const Bounds cases[] = {
        {-DBL_MAX, DBL_MAX},                       // hi - lo overflows
        {std::nextafter(DBL_MAX, 0.0), DBL_MAX},   // same sign, near overflow
        {-DBL_MAX, -std::nextafter(DBL_MAX, 0.0)},
        {1.0, std::nextafter(1.0, 2.0)},           // adjacent doubles
    };
    for (const Bounds& c : cases) {
        SeededRng r(41);
        for (int i = 0; i < 1000; ++i) {
            const double x = DrawUniform(r, c.lo, c.hi);
            ASSERT_TRUE(std::isfinite(x));
            ASSERT_GE(x, c.lo);
            ASSERT_LE(x, c.hi);
        }
    }
}

TEST(SeededRng, UniformInvalidArgumentsRejectedWithoutSideEffects) {
    struct Case {
        double lo;
        double hi;
    };
    const Case cases[] = {
        {kNaN, 1.0}, {0.0, kNaN},  {-kInf, 1.0}, {0.0, kInf},
        {-kInf, kInf}, {2.0, 1.0}, {DBL_MAX, -DBL_MAX},
    };
    for (const Case& c : cases) {
        SeededRng r(51);
        const SeededRng before = r;
        double out = kSentinel;
        const auto status = r.uniform(c.lo, c.hi, out);
        EXPECT_FALSE(status.is_ok());
        EXPECT_EQ(out, kSentinel);
        ExpectSameEngineState(r, before);
    }
}

// ---- normal --------------------------------------------------------------

TEST(SeededRng, NormalSameSeedRepeatsAndDifferentSeedsDiffer) {
    SeededRng a(61);
    SeededRng b(61);
    SeededRng c(62);
    int differing = 0;
    for (int i = 0; i < 200; ++i) {
        const double xa = DrawNormal(a, 0.0, 1.0);
        EXPECT_EQ(xa, DrawNormal(b, 0.0, 1.0));  // same process, same library
        if (xa != DrawNormal(c, 0.0, 1.0)) {
            ++differing;
        }
    }
    EXPECT_EQ(differing, 200);
}

TEST(SeededRng, NormalSamplesAreFiniteAndBoundedByAlgorithm) {
    // Accepted pairs satisfy s >= 2^-104 (u, v are multiples of 2^-52), so
    // |z| <= sqrt(-2 ln 2^-104).
    const double z_max = std::sqrt(2.0 * 104.0 * std::log(2.0));
    SeededRng r(71);
    for (int i = 0; i < 20000; ++i) {
        const double z = DrawNormal(r, 0.0, 1.0);
        ASSERT_TRUE(std::isfinite(z));
        ASSERT_LE(std::abs(z), z_max * (1.0 + 1e-12));
    }
}

TEST(SeededRng, NormalMatchesPolarReferenceAndDrawCount) {
    SeededRng r(81);
    SeededRng ref(81);
    for (int i = 0; i < 500; ++i) {
        const double z = ReferencePolar(ref);
        EXPECT_DOUBLE_EQ(DrawNormal(r, 0.0, 1.0), z);
    }
    // Identical engine state afterwards: same number of draws, nothing cached.
    ExpectSameEngineState(r, ref);
}

TEST(SeededRng, NormalConsumesAtLeastOnePairPerCall) {
    SeededRng fresh(81);
    SeededRng used(81);
    (void)DrawNormal(used, 0.0, 1.0);
    EXPECT_NE(fresh.next_u64(), used.next_u64());
}

TEST(SeededRng, NormalAppliesMeanAndSigma) {
    SeededRng a(91);
    SeededRng b(91);
    for (int i = 0; i < 100; ++i) {
        const double z = DrawNormal(b, 0.0, 1.0);
        EXPECT_DOUBLE_EQ(DrawNormal(a, 10.0, 2.5), 10.0 + 2.5 * z);
    }
}

TEST(SeededRng, NormalZeroSigmaReturnsMeanWithoutConsumingState) {
    const double sigmas[] = {0.0, -0.0};
    for (double sigma : sigmas) {
        SeededRng r(101);
        const SeededRng before = r;
        double out = kSentinel;
        ASSERT_TRUE(r.normal(-4.5, sigma, out).is_ok());
        EXPECT_EQ(out, -4.5);
        ExpectSameEngineState(r, before);
    }
}

TEST(SeededRng, NormalInvalidArgumentsRejectedWithoutSideEffects) {
    struct Case {
        double mean;
        double sigma;
    };
    const Case cases[] = {
        {kNaN, 1.0}, {kInf, 1.0}, {-kInf, 1.0}, {0.0, kNaN},
        {0.0, kInf}, {0.0, -1.0}, {0.0, -DBL_MIN},
    };
    for (const Case& c : cases) {
        SeededRng r(111);
        const SeededRng before = r;
        double out = kSentinel;
        const auto status = r.normal(c.mean, c.sigma, out);
        EXPECT_FALSE(status.is_ok());
        EXPECT_EQ(out, kSentinel);
        ExpectSameEngineState(r, before);
    }
}

// Fixture: with seed 9 the first standard-normal variate is z = 3.63 (seed 1
// gives z = -0.039). With mean 0 and sigma = DBL_MAX the result sigma*z
// overflows whenever |z| > 1 and is finite whenever |z| < 1. The margins are
// large, so the outcome does not depend on last-bit libm differences.
TEST(SeededRng, NormalOverflowIsRejectedAndEngineStateRolledBack) {
    SeededRng probe(9);
    const double z = DrawNormal(probe, 0.0, 1.0);
    ASSERT_GT(std::abs(z), 2.0);  // fixture precondition

    SeededRng r(9);
    const SeededRng before = r;
    double out = kSentinel;
    const auto status = r.normal(0.0, DBL_MAX, out);
    EXPECT_FALSE(status.is_ok());
    EXPECT_EQ(out, kSentinel);
    ExpectSameEngineState(r, before);

    // The rolled-back generator reproduces the original first variate.
    EXPECT_EQ(DrawNormal(r, 0.0, 1.0), z);
}

TEST(SeededRng, NormalLargeSigmaWithinRangeSucceeds) {
    SeededRng probe(1);
    const double z = DrawNormal(probe, 0.0, 1.0);
    ASSERT_LT(std::abs(z), 0.5);  // fixture precondition

    SeededRng r(1);
    double out = kSentinel;
    ASSERT_TRUE(r.normal(0.0, DBL_MAX, out).is_ok());
    EXPECT_TRUE(std::isfinite(out));
    EXPECT_DOUBLE_EQ(out, DBL_MAX * z);
}

// ---- Statistical sanity (fixtures and bounds in the file header) ---------

TEST(SeededRng, Uniform01SampleMoments) {
    SeededRng r(12345);
    const Moments m = SampleMoments([&] { return r.uniform_01(); });
    const double se_mean = std::sqrt(1.0 / 12.0 / kStatN);
    const double se_var = std::sqrt((1.0 / 80.0 - 1.0 / 144.0) / kStatN);
    EXPECT_NEAR(m.mean, 0.5, 5.0 * se_mean);
    EXPECT_NEAR(m.variance, 1.0 / 12.0, 5.0 * se_var);
}

TEST(SeededRng, UniformRangeSampleMoments) {
    SeededRng r(2);
    const Moments m = SampleMoments([&] { return DrawUniform(r, -3.0, 5.0); });
    const double width = 8.0;
    const double se_mean = width * std::sqrt(1.0 / 12.0 / kStatN);
    const double se_var =
        width * width * std::sqrt((1.0 / 80.0 - 1.0 / 144.0) / kStatN);
    EXPECT_NEAR(m.mean, 1.0, 5.0 * se_mean);
    EXPECT_NEAR(m.variance, width * width / 12.0, 5.0 * se_var);
}

TEST(SeededRng, NormalStandardSampleMoments) {
    SeededRng r(3);
    const Moments m = SampleMoments([&] { return DrawNormal(r, 0.0, 1.0); });
    EXPECT_NEAR(m.mean, 0.0, 5.0 / std::sqrt(static_cast<double>(kStatN)));
    EXPECT_NEAR(m.variance, 1.0, 5.0 * std::sqrt(2.0 / kStatN));
}

TEST(SeededRng, NormalScaledSampleMoments) {
    const double mean = 10.0;
    const double sigma = 2.5;
    SeededRng r(4);
    const Moments m = SampleMoments([&] { return DrawNormal(r, mean, sigma); });
    EXPECT_NEAR(m.mean, mean,
                5.0 * sigma / std::sqrt(static_cast<double>(kStatN)));
    EXPECT_NEAR(m.variance, sigma * sigma,
                5.0 * sigma * sigma * std::sqrt(2.0 / kStatN));
}
