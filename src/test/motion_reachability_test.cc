#include "core/localization/lidar_loc/motion_reachability.h"

#include <cstdlib>
#include <iostream>
#include <limits>

using lightning::loc::MotionReachability;
using lightning::loc::ReachabilityEvidence;

static void Check(bool ok, const char* reason) {
    if (!ok) { std::cerr << reason << '\n'; std::exit(1); }
}

static void Feed(MotionReachability& m, double v = 1.) {
    m.Reset();
    for (int i=0; i<=150; ++i) {
        const double t = 10.+i*.02;
        m.ObserveWheel(t,v,12.);
        if (i<=50 && i%5==0) m.ObserveTracking(t,(t-10)*v,0.,true);
    }
}

int main() {
    MotionReachability m;
    Check(!m.Snapshot(12,true).stamp,"no anchor");
    Feed(m);
    const auto e = m.Snapshot(12,true);
    Check(!m.Snapshot(12,false).stamp,"cold start");
    Check(std::abs(e.distance-1.)<1e-6,"integrate bracketed samples only");
    Check(!m.Veto(e,12,2,0) && !m.Veto(e,12,1,1),"credible straight or turning candidate");
    Check(m.Veto(e,12,9,0),"distant candidate");
    Check(!m.Veto(e,12.1,9,0),"wrong request time");
    Check(!m.Snapshot(13.001,true).stamp,"no extrapolation");
    Feed(m,-1.);
    Check(m.Veto(m.Snapshot(12,true),12,-9,0),"reverse");
    Feed(m,0.);
    Check(!m.Snapshot(12.,true).stamp,"zero stream cannot prove stop");
    Feed(m);
    m.ObserveWheel(13.2,1.,0.);
    Check(!m.Snapshot(13.2,true).stamp,"gap");
    Feed(m);
    m.ObserveWheel(13.,1.,0.);
    Check(!m.Snapshot(13.,true).stamp,"repeated timestamp");
    Feed(m);
    m.ObserveWheel(12.9,1.,0.);
    Check(!m.Snapshot(12.9,true).stamp,"rollback");
    Feed(m);
    m.ObserveWheel(13.02,4.,0.);
    Check(!m.Snapshot(13.02,true).stamp,"speed spike");
    Feed(m,.2);
    m.ObserveWheel(13.02,-.2,0.);
    Check(!m.Snapshot(13.02,true).stamp,"direction change");
    Feed(m);
    m.ObserveTracking(11.1,8.,0.,true);
    Check(!m.Snapshot(12.,true).stamp,"anchor discontinuity");
    Feed(m);
    m.ObserveTracking(11.1,1.1,0.,false);
    Check(!m.Snapshot(12.,true).stamp,"untrusted anchor");
    Feed(m);
    m.ObserveWheel(13.02,std::numeric_limits<double>::quiet_NaN(),0.);
    Check(!m.Snapshot(13.02,true).stamp,"invalid speed");
    Feed(m);
    for(int i=151; i<=360; ++i) m.ObserveWheel(10.+i*.02,1.,0.);
    Check(!m.Snapshot(17.1,true).stamp,"expired anchor");
    std::cout << "motion reachability passed\n";
}
