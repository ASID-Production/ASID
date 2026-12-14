#include "gtest/gtest.h"
#include "../../src/Classes/Reader.h"
#include <chrono>
#include <array>
#include <cmath>
#include <numbers>
TEST(DensityParserTest, RejectsMalformedFilesInRelease) {
    const auto path=std::filesystem::temp_directory_path()/
        ("cpplib-density-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".txt");
    struct Cleanup { std::filesystem::path file; ~Cleanup() {std::error_code ec; std::filesystem::remove(file,ec);} } cleanup{path};
    for(const char* input:{"", "-1\n", "119\n", "1\n1 .1 1 0\n", "1\n1 .1 1 577\n",
        "1\n1 0 1 1\n2\n", "1\n1 .1 1 1\nnan\n", "1\n1 .1 1 2\n2\n",
        "1\n1 .1 1 1\n2junk\n", "1\n1 .1 1 1\n2\n1 .1 1 1\n2\n",
        "1\n1 4.9406564584124654e-324 9.8813129168249309e-324 1\n2\n"}) {
        std::ofstream(path)<<input;
        EXPECT_THROW((void)cpplib::DensityParser::parse_file(path),std::exception)<<input;
    }
    std::ofstream(path)<<"1\n1 .1 1 1\n2\n";
    const auto parsed=cpplib::DensityParser::parse_file(path);
    ASSERT_EQ(parsed.size(),2);
    EXPECT_DOUBLE_EQ(parsed[1].spline.radius(),0.529177210544);
}

namespace {
// One interval reproduces f(r) = r^3 - 3*r^2 + 4 on [1,2] bohr;
// the core is f=2 and the tail is zero. No production conversion constants
// are used in expected values below.
cpplib::RadialSpline loadAtomicProfile() {
    const auto path = std::filesystem::temp_directory_path() /
        ("cpplib-density-units-" + std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()) + ".txt");
    struct Cleanup {
        std::filesystem::path file;
        ~Cleanup() { std::error_code ec; std::filesystem::remove(file, ec); }
    } cleanup{path};
    std::ofstream(path) << "1\n1 1 2 1\n2\n";
    return cpplib::DensityParser::parse_file(path)[1];
}
constexpr double bohr = 0.529177210544;
constexpr double density_scale = 1 / (4 * std::numbers::pi * bohr * bohr * bohr);
}

TEST(DensityParserTest, ConvertsRadiiDensityAndCartesianDerivativesAtLoadTime) {
    const auto spline = loadAtomicProfile();
    EXPECT_DOUBLE_EQ(spline.spline.r0(), bohr);
    EXPECT_DOUBLE_EQ(spline.spline.radius(), 2 * bohr);
    const auto core = spline.evaluate({0,0,0});
    EXPECT_NEAR(core.val, 2 * density_scale, 1e-14);
    for (int i = 0; i < 3; ++i) {
        EXPECT_EQ(core.grad[i], 0);
        for (int j = 0; j < 3; ++j) EXPECT_EQ(core.hess.El(i,j), 0);
    }

    const cpplib::RadialSpline::PointType p{1.1 * bohr, .4 * bohr, .2 * bohr};
    const auto v = spline.evaluate(p);
    const double r = std::hypot(1.1, .4, .2);
    const double f = r*r*r - 3*r*r + 4;
    const double first = 3*r*r - 6*r;
    const double second = 6*r - 6;
    EXPECT_NEAR(v.val, density_scale * f, 1e-13);
    for (int i = 0; i < 3; ++i) {
        const double ui = p[i] / (bohr * r);
        EXPECT_NEAR(v.grad[i], density_scale / bohr * first * ui, 1e-12);
        for (int j = 0; j < 3; ++j) {
            const double uj = p[j] / (bohr * r);
            const double expected = density_scale / (bohr * bohr) *
                ((second - first/r) * ui * uj + (i == j ? first/r : 0));
            EXPECT_NEAR(v.hess.El(i,j), expected, 1e-11);
        }
    }
    EXPECT_NEAR(spline.evaluate({2 * bohr,0,0}).val, 0, 1e-13);
    EXPECT_EQ(spline.evaluate({2.1 * bohr,0,0}).val, 0);
}

TEST(DensityParserTest, ConversionPreservesElectronPopulation) {
    const auto spline = loadAtomicProfile();
    // Four-point GL is exact for rho(r)*r^2 on each polynomial interval.
    constexpr std::array<double,4> x{
        -.8611363115940526, -.3399810435848563, .3399810435848563, .8611363115940526};
    constexpr std::array<double,4> w{
        .3478548451374539, .6521451548625461, .6521451548625461, .3478548451374539};
    double population = 0;
    for (int interval = 0; interval < 2; ++interval) {
        for (size_t k = 0; k < x.size(); ++k) {
            const double r = bohr * (interval + (x[k] + 1) / 2);
            population += 4 * std::numbers::pi * (bohr / 2) * w[k] *
                spline.evaluate({r,0,0}).val * r*r;
        }
    }
    // Integral of f(r)*r^2 in bohr: 2/3 (core) + 37/30 (shell).
    EXPECT_NEAR(population, 1.9, 1e-13);
}
