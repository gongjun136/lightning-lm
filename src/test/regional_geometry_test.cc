#include "core/localization/lidar_loc/regional_geometry.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace {
using lightning::loc::RegionalGeometry;
using lightning::loc::CompareRegionalGeometry;
constexpr double miss = std::numeric_limits<double>::infinity();

void Require(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}

void Sector(RegionalGeometry& g, int sector, unsigned lidar, bool hit, int repeat = 2) {
    const double angle = (sector + .5)*std::acos(-1.)/4.;
    for (double r : {9., 12., 15.})
        for (double z : {-2.6, -1., .2})
            for (int i=0; i<repeat; ++i)
                g.Observe(r*std::cos(angle),r*std::sin(angle),z,lidar,hit?.05:miss,.25);
}

RegionalGeometry::Summary Scene(bool hit, bool only_one_lidar = false, unsigned frame = 1) {
    RegionalGeometry g(frame);
    for (int i : {0,3,6}) Sector(g,i,only_one_lidar?0:i/3,hit);
    return g.Summarize();
}
}

int main() {
    const auto a = Scene(true), b = Scene(false);
    auto win = CompareRegionalGeometry(a,b);
    Require(win.winner==1 && win.sectors==3 && win.a_wins==3 && win.margin==1.,
            "three independent sectors support the better pose");
    Require(CompareRegionalGeometry(b,a).winner==-1, "symmetric comparison");
    Require(CompareRegionalGeometry(a,a).winner==0, "equal candidates");
    Require(CompareRegionalGeometry(a,Scene(false,false,2)).winner==0, "different timestamps");
    Require(CompareRegionalGeometry(Scene(true,true),Scene(false,true)).winner==0, "one lidar");
    Require(CompareRegionalGeometry(a,{}).winner==0, "missing evidence");

    RegionalGeometry flat, wall, wall_alt, clutter, sparse, left, right;
    for (int i=0;i<8;++i) {
        for (int j=0;j<10000;++j)
            flat.Observe((i-4)*5.,(2-i)*3.,-2.5+(j%2 ? .02 : -.02),i%3,.01,.25);
        if (i<5) {
            Sector(wall,i,i%3,true,1000);
            Sector(wall_alt,i,i%3,false);
        }
        Sector(sparse,i,i%3,true,1);
        for (double h : {-2.,-.7,.8}) {
            clutter.Observe(2.,3.,h,0,.1,.25);
            clutter.Observe(10.,10.,h,255,.1,.25);
            clutter.Observe(miss,3.,h,0,.1,.25);
            clutter.Observe(8.,3.,std::nan(""),0,.1,.25);
        }
    }
    Require(flat.Summarize().columns==0, "dense flat ground straddling band boundary");
    Require(sparse.Summarize().columns==0, "isolated returns");
    Require(clutter.Summarize().columns==0, "vehicle, invalid ids or nonfinite input");
    Require(CompareRegionalGeometry(wall.Summarize(),wall_alt.Summarize()).winner==0,
            "one wall across five adjacent sectors");
    for (int i : {0,3,6}) {
        Sector(left,i,i/3,true);
        Sector(right,i,i/3,false);
    }
    Sector(left,4,1,false);
    Sector(right,4,1,true,3000);
    auto disputed=CompareRegionalGeometry(left.Summarize(),right.Summarize());
    Require(disputed.winner==0 && disputed.a_wins==3 && disputed.b_wins==1 &&
            disputed.margin==.5, "dense opposing region counts once and vetoes");
    using lightning::loc::SurroundedAdvantage;
    Require(!SurroundedAdvantage(31, 7, 5, 0, 5, 1.), "a one-sided wall cannot disambiguate");
    Require(!SurroundedAdvantage(255, 1, 5, 0, 8, .5), "a single sensor cannot disambiguate");
    Require(!SurroundedAdvantage(255, 3, 3, 1, 8, .5), "an opposing sector vetoes");
    Require(!SurroundedAdvantage(255, 3, 2, 0, 8, .5), "shared structure cannot win");
    Require(!SurroundedAdvantage(255, 3, 3, 0, 8, .1), "near tie");
    RegionalGeometry ring, alternate;
    for (int i=0; i<8; ++i) {
        Sector(ring, i, i%3, true);
        Sector(alternate, i, i%3, i>=3);
    }
    const auto c = CompareRegionalGeometry(ring.Summarize(), alternate.Summarize());
    Require(c.winner==0 && SurroundedAdvantage(c.a_support, c.a_lidars, c.a_wins, c.b_wins, c.sectors, c.margin),
            "three contrasting sectors with all-around independent coverage");
    auto partial=a;
    partial.regions[0][0].columns--;
    Require(CompareRegionalGeometry(partial,b).winner==0,"inconsistent sampling");
    auto invalid=a;
    invalid.regions[0][0].support=std::nan("");
    Require(CompareRegionalGeometry(invalid,b).winner==0,"nonfinite score");
    return 0;
}
