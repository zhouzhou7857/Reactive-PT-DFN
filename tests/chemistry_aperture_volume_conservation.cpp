// Independent physical check: for full aperture, dV_void = length*width*db.
// Returns 1 when the code violates this identity, 0 when all checks pass.
#include "Chemistry/Chemistry.h"
#include <cmath>
#include <iomanip>
#include <iostream>
int main() {
    ResetChemistryParametersToDefaults();
    bool ok=true;
    std::cout << std::setprecision(17);
    for(double width: {1.0,2.0}) {
        ConfigureFractureOutOfPlaneThickness(width);
        for(double dv: {-1e-9,1e-9}) {
            const double length=0.1;
            const double db=ComputeApertureChangeFromMineralVolume(dv,length);
            const double reconstructed=length*width*db;
            const double ratio=reconstructed/dv;
            std::cout << "width=" << width << " signed_dV=" << dv << " delta_b=" << db
                      << " reconstructed_dV=" << reconstructed << " ratio=" << ratio << '\n';
            if(std::fabs(ratio-1.0)>1e-12) ok=false;
        }
    }
    std::cout << (ok?"PASS":"FAIL: full-aperture volume conservation") << '\n';
    return ok?0:1;
}
