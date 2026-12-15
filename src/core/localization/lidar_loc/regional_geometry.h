#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>

namespace lightning::loc {

// Only compare hypotheses from one scan. All coordinates are relative to the
// primary lidar, with the same gravity-aligned LO axes for every hypothesis.
class RegionalGeometry {
   public:
    static constexpr int kSectors = 8, kLidars = 4;
    struct Region {
        unsigned columns = 0;
        double support = 0.;  // sum of individual column overlap ratios
    };
    struct Summary {
        std::array<std::array<Region, kLidars>, kSectors> regions{};
        std::uint64_t frame_id = 0;
        unsigned columns = 0;
    };
    explicit RegionalGeometry(std::uint64_t frame_id = 0) : frame_id_(frame_id) {}
    // Pass +infinity for a missing neighbor, including points outside the map.
    void Observe(double x, double y, double z, unsigned lidar, double nearest_sq, double max_sq) {
        const double r2 = x*x + y*y;
        if (lidar >= kLidars || !(r2 >= 4.5*4.5 && r2 <= 80.*80.) ||
            !(z >= -4. && z < 4.) || !(max_sq > 0.) || !std::isfinite(max_sq)) return;
        const unsigned ix = static_cast<unsigned>(static_cast<int>(std::floor(x)) + 81);
        const unsigned iy = static_cast<unsigned>(static_cast<int>(std::floor(y)) + 81);
        const unsigned key = (lidar << 16) | (ix << 8) | iy;
        auto& column = cells_[key];
        const int band = static_cast<int>(std::floor(z*2.)) + 8;
        ++column.total[band];
        if (nearest_sq >= 0. && nearest_sq <= max_sq) ++column.hits[band];
    }

    Summary Summarize() const {
        Summary out;
        out.frame_id = frame_id_;
        for (const auto& entry : cells_) {
            const auto& c = entry.second;
            int first = 16, last = -1, bands = 0;
            double support = 0.;
            for (int j = 0; j < 16; ++j) {
                if (c.total[j] < 2) continue;
                if (!bands) first = j;
                last = j;
                ++bands;
                support += static_cast<double>(c.hits[j]) / c.total[j];
            }
            // Require two populated height bands with centers >= 1 m apart.
            // Each vertical band gets one vote, irrespective of ground density.
            if (last - first < 2) continue;
            const int x = static_cast<int>((entry.first >> 8) & 255) * 2 - 161;
            const int y = static_cast<int>(entry.first & 255) * 2 - 161;
            const int octant = y > 0 ? (x > 0 ? (x > y ? 0:1) : (-x < y ? 2:3))
                                     : (x < 0 ? (x < y ? 4:5) : (x < -y ? 6:7));
            auto& r = out.regions[octant][entry.first >> 16];
            ++r.columns;
            r.support += support / bands;
            ++out.columns;
        }
        return out;
    }

   private:
    struct Column { std::array<unsigned,16> total{}, hits{}; };
    std::uint64_t frame_id_;
    std::unordered_map<unsigned,Column> cells_;
};

struct RegionalComparison {
    int winner = 0;  // +1 supports a, -1 supports b, 0 is inconclusive
    int sectors = 0, a_wins = 0, b_wins = 0;
    unsigned a_directions = 0, b_directions = 0, a_lidars = 0, b_lidars = 0;
    unsigned a_support = 0, b_support = 0;
    double margin = 0.;  // mean signed sector overlap difference
};

// A wall on one side may fill up to five adjacent octants. Its azimuth
// coverage alone must never be enough to resolve a disagreement.
inline bool RegionalCoverage(unsigned mask, unsigned lidars) {
    if (!mask || !(lidars & (lidars-1))) return false;
    const unsigned twice = mask | (mask << 8);
    for (int i=0; i<8; ++i) if (((twice >> i) & 7u) == 0) return false;
    return true;
}

// Some sectors support both poses in repetitive terrain. They never count
// as wins. Only use these as coverage if the winning structure surrounds the
// vehicle, three distinct sectors discriminate, and two sensors agree.
inline bool SurroundedAdvantage(unsigned support, unsigned ids, int wins, int losses,
                                int sectors, double margin) {
    unsigned n = 0;
    for (unsigned m=support; m; m &= m-1) ++n;
    return !losses && wins >= 3 && sectors >= 6 && n >= 6 && margin >= .25 &&
           RegionalCoverage(support, ids);
}

inline RegionalComparison CompareRegionalGeometry(const RegionalGeometry::Summary& a,
                                                   const RegionalGeometry::Summary& b) {
    RegionalComparison result;
    if (a.frame_id != b.frame_id || a.columns != b.columns) return {};
    for (int i=0; i<RegionalGeometry::kSectors; ++i) {
        double sa = 0., sb = 0.;
        unsigned a_ids = 0, b_ids = 0, count = 0;
        for (int l=0; l<RegionalGeometry::kLidars; ++l) {
            const auto& ma = a.regions[i][l];
            const auto& mb = b.regions[i][l];
            if (ma.columns != mb.columns) return {};
            if (ma.columns < 3) continue;
            const double x = ma.support/ma.columns, y = mb.support/mb.columns;
            if (!(x >= 0 && x <= 1 && y >= 0 && y <= 1)) return {};
            if (x-y >= .12 && x >= .60) a_ids |= 1u<<l;
            if (y-x >= .12 && y >= .60) b_ids |= 1u<<l;
            sa += x;
            sb += y;
            ++count;
        }
        if (!count) continue;
        ++result.sectors;
        sa /= count;
        sb /= count;
        result.margin += sa-sb;
        if (sa >= .80 && !b_ids) result.a_support |= 1u<<i;
        if (sb >= .80 && !a_ids) result.b_support |= 1u<<i;
        if (sa-sb >= .12 && sa >= .60 && a_ids && !b_ids) {
            ++result.a_wins;
            result.a_directions |= 1u<<i;
            result.a_lidars |= a_ids;
        }
        if (sb-sa >= .12 && sb >= .60 && b_ids && !a_ids) {
            ++result.b_wins;
            result.b_directions |= 1u<<i;
            result.b_lidars |= b_ids;
        }
    }
    if (result.sectors) result.margin /= result.sectors;
    if (!result.b_wins && result.margin >= .10 && RegionalCoverage(result.a_directions,result.a_lidars))
        result.winner = 1;
    if (!result.a_wins && result.margin <= -.10 && RegionalCoverage(result.b_directions,result.b_lidars))
        result.winner = -1;
    return result;
}
}  // namespace lightning::loc
