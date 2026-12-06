#include "gtest/gtest.h"
#include "../../src/Classes/Geometry.h"
using namespace cpplib::geometry;
TEST(GridRegressionTest, NonperiodicVisitsAdjacentBucketsWithoutBoundaryContacts) {
    for(double cutoff:{1.0,2.0,6.0,12.0}) {
        Cell<double> cell(10,10,10,90,90,90);
        std::vector<Point<double>> points{{0.01,0.01,0.01},{0.99,0.99,0.99},{0.49,0.5,0.5},{0.51,0.5,0.5}};
        SG<double> grid(cell,false,cutoff); grid.updateOnlyPoints(points);
        const auto contacts=grid.findAllContacts();
        using Record = std::tuple<size_t, size_t, uint8_t>;
        std::vector<Record> expected, actual;
        for(size_t i=0;i<points.size();++i) for(size_t j=i+1;j<points.size();++j)
            if((cell.fracToCart()*(points[i]-points[j])).rSq()<=cutoff*cutoff)
                expected.emplace_back(i, j, 13);
        for(const auto& bond:contacts)
            actual.emplace_back(bond.first, bond.second, bond.shiftcode.get_code());
        std::sort(actual.begin(), actual.end());
        EXPECT_EQ(actual, expected);
    }
}
TEST(GridRegressionTest, FindsContactsInSkewCells) {
    const Cell<double> cell(30, 30, 10, 90, 90, 30);
    SG<double> grid(cell, true, 6);
    grid.updateOnlyPoints({{.19,.57,.5}, {.41,.38,.5}});
    const auto contacts = grid.findAllContacts();
    ASSERT_EQ(contacts.size(), 1u);
    EXPECT_EQ(contacts.front().shiftcode.get_code(), 13);
    EXPECT_NEAR(std::sqrt(contacts.front().dist_sq), 3.30004, 1e-5);
}
TEST(GridRegressionTest, CellChangeAndFailedRebuildKeepQueriesCoherent) {
    const Cell<double> small(10, 10, 10, 90, 90, 90);
    const Cell<double> large(20, 20, 20, 90, 90, 90);
    const std::vector<Point<double>> points{{.40,.5,.5}, {.55,.5,.5}};
    SG<double> grid(small, false, 2);
    grid.updateOnlyPoints(points);
    ASSERT_EQ(grid.findAllContacts().size(), 1u);
    EXPECT_THROW(grid.updateCellAndPoints(points, .005, large), std::length_error);
    EXPECT_THROW(grid.updateCellAndPoints(points, 0., large), std::invalid_argument);
    EXPECT_EQ(grid.findAllContacts().size(), 1u);
    grid.setCell(large);
    EXPECT_TRUE(grid.findAllContacts().empty());
    EXPECT_NEAR(grid.position_cart(1)[0], 11., 1e-12);
}
TEST(GridRegressionTest, ExcludesOnlyTheCentralSelfImage) {
    const Cell<float> cell(5, 20, 20, 90, 90, 90);
    SG<float> grid(cell, true, 12.f);
    grid.updateOnlyPoints({{.5f,.5f,.5f}});
    const auto neighbors = grid.query(0);
    ASSERT_EQ(neighbors.size(), 2u);
    EXPECT_EQ(neighbors[0].shiftcode.get_shift()[0], -1);
    EXPECT_EQ(neighbors[1].shiftcode.get_shift()[0], 1);
}
TEST(GridRegressionTest, PbcBoundaryContactIsOptional) {
    Cell<double> cell(10,10,10,90,90,90);
    for(bool periodic:{false,true}) {
        SG<double> grid(cell,periodic,1);
        grid.updateOnlyPoints({{0.01,0.5,0.5},{0.99,0.5,0.5}});
        EXPECT_EQ(grid.findAllContacts().size(),periodic?1:0);
    }
}
