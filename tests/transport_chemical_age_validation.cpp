// Test the production accumulator and lifecycle helpers directly. The oracle
// uses long-double cumulative F at independently specified exposure endpoints.
#include "../src/Transport/Transport.cpp"
#include <functional>

static void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
static void near(double actual,long double expected,const char* message){
    if(std::fabs((long double)actual-expected)>1e-24L+2e-12L*std::fabs(expected))
        throw std::runtime_error(message);
}
static void rejects(const std::function<void()>& f){
    bool rejected=false;try{f();}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"Expected a clear error for unsupported/invalid input");
}
static const double bref=1.2047489372293004e-5;
static const double a1=-1.4650736669316428e-5,a2=-8.851617477936802e-6;
static const double k1=.0011146731148718614,k2=.0001226584957527724;
static long double oracle(long double t){
    return a1*(-std::expm1(-(long double)k1*t))+a2*(-std::expm1(-(long double)k2*t));
}
static void configure(const std::string& mode){
    ResetChemistryParametersToDefaults();
    ConfigureMineralVolumeLaw(a1,k1,a2,k2,0);
    ConfigureMineralVolumeScaling(.050405322223849996);
    ConfigureChemicalAge(mode,bref,7e7,"custom_delta_v","gypsum",0,0);
}
static NetworkMeshes network(){
    NetworkMeshes net;
    for(int i=0;i<2;++i){
        FractureMesh mesh;
        mesh.mesh_index=i;mesh.original_mesh_index=i;mesh.fracture_index=i;
        mesh.p_ori=FluxPoint2D(-.02+.01*i,0,i);
        mesh.p_tar=FluxPoint2D(-.01+.01*i,0,i+1);
        mesh.aperture=bref;mesh.velocity=.001;
        net.meshes.push_back(mesh);
    }
    net.meshes[1].aperture=bref/2;
    return net;
}
struct Parcel {
    Particle p;std::map<int,double> dv,calcite,gypsum;
    Parcel(){p.t=0;p.no=0;p.representative_volume=1e-6;}
    void step(const NetworkMeshes& net,int mesh,double dt){
        p.mesh_index=mesh;
        AccumulateParticleMineralVolumeChange(p,net,mesh,dt,dv,calcite,gypsum);
        p.t+=dt;
    }
    double total(){double v=0;for(auto x:dv)v+=x.second;return v;}
    double scale(){return p.representative_volume/.050405322223849996;}
};
int main(){
    try{
        auto net=network();
        RngStream_a physical_rng;RngStream_a same_rng=physical_rng;
        double physical_old=0,physical_new=0;
        const double advection=net.meshes[0].Mesh_Time_Advection(pointcpp<double>(-.02,0),pointcpp<double>(-.01,0));
        configure("travel_time");
        require(net.meshes[0].Get_Total_Time_From_Advec_Time1D(physical_old,advection,1e-30,0,physical_rng,0),"Physical transit failed");
        configure("surface_weighted");
        require(net.meshes[0].Get_Total_Time_From_Advec_Time1D(physical_new,advection,1e-30,0,same_rng,0),"Physical transit failed");
        near(physical_old,10,"Uniform physical transit oracle");near(physical_new,physical_old,"Clock changed uniform physical transit");
        configure("travel_time");Parcel old;old.step(net,0,100);old.step(net,0,300);
        configure("surface_weighted");Parcel uniform;uniform.step(net,0,100);uniform.step(net,0,300);
        near(uniform.total(),old.total(),"Uniform aperture modes differ");
        near(uniform.p.particle_age,400,"Physical age changed");near(uniform.p.chemical_age,400,"Uniform exposure");
        Parcel half;half.step(net,1,400);
        near(half.p.chemical_age,800,"Half aperture must double exposure");
        near(half.total(),oracle(800)*half.scale(),"Half-aperture endpoint difference");
        half.step(net,1,1e10);
        near(half.total(),((long double)a1+a2)*half.scale(),"Final capacity must not double");
        require(chemical_age_diag::state().extrapolated>0,"Extrapolation must be counted");
        require(std::isfinite(ComputeParticleSegmentMineralVolumeChange(1e308,1e308,1e-6,bref)),"Stable saturated function");
        near(ChemicalAgeEnd(0,1,bref/1e9),1e9,"Surface ratio must not be capped");

        // Partial segment residence straddles an actual geometry application.
        // Exposure: 100 + 2*50 + 4*75 = 500 s, physical time = 225 s.
        Parcel forward;forward.step(net,0,100);forward.step(net,1,50);
        bool rebuild=false;std::set<int> logged;
        ApplyAccumulatedGeometryChange(net,1,-bref/4*.01,rebuild,logged);
        near(net.meshes[1].aperture,bref/4,"Full-aperture geometry update");
        forward.step(net,1,75);
        near(forward.p.chemical_age,500,"Exposure lost/rescaled across geometry update");
        near(forward.p.particle_age,225,"Physical time across geometry update");
        near(forward.total(),oracle(500)*forward.scale(),"Telescoping reaction over updated geometry");
        Parcel reverse;reverse.step(net,1,75);
        ApplyAccumulatedGeometryChange(net,1,bref/4*.01,rebuild,logged);
        reverse.step(net,1,50);reverse.step(net,0,100);
        near(reverse.p.chemical_age,500,"Reverse exposure");near(reverse.total(),forward.total(),"Order-independent total exposure");
        require(std::fabs(reverse.dv[0]-forward.dv[0])>1e-15,"Segment allocation should depend on order");

        // Valid mesh remapping and vector compaction keep both accumulated ages.
        auto rebuilt=net;rebuilt.meshes[1].mesh_index=17;
        int mapped=FindMatchingMeshIndex(rebuilt,net.meshes[1]);require(mapped==17,"Valid remap failed");
        std::vector<Particle> compacted;compacted.push_back(forward.p);compacted[0].mesh_index=mapped;
        near(compacted[0].chemical_age,500,"Copy/remap reset chemical age");
        near(compacted[0].particle_age,225,"Copy/remap reset physical age");
        ResetParticleForInlet(compacted[0],300);
        near(compacted[0].chemical_age,0,"Reinjection chemical reset");near(compacted[0].particle_age,0,"Reinjection physical reset");
        Parcel gap;gap.step(net,0,10);gap.p.M=pointcpp<double>(-.01,0);gap.p.t_in_fract=0;
        Domain domain(.1,.1);std::set<int> nodes={0,1,2};
        require(ReassignToNearestConnectedEndpoint(gap.p,net,domain,nodes,60,true),"Relocation failed");
        near(gap.p.particle_age,60,"Relocation physical timing changed");
        near(gap.p.chemical_age,10,"Numerical relocation fabricated exposure");
        require(chemical_age_diag::state().gaps>0,"Relocation gap uncounted");
        configure("travel_time");Parcel legacy_gap;legacy_gap.p=gap.p;
        ReassignToNearestConnectedEndpoint(legacy_gap.p,net,domain,nodes,70,true);
        near(legacy_gap.p.particle_age,70,"Legacy relocation timing");
        near(legacy_gap.p.chemical_age,70,"Legacy clock synchronization");
        configure("surface_weighted");Parcel closed;auto shut=net;shut.meshes[0].aperture=0;
        closed.step(shut,0,20);near(closed.p.chemical_age,0,"Closed segment exposure");near(closed.total(),0,"Closed segment reaction");
        // Reproduce the full-run failure: cutoff aperture=0 but stale velocity
        // remains positive until the next geometry rebuild. Test the actual
        // displacement entry, not just the downstream accumulator.
        Transport closed_transport;closed_transport.net_mesh=shut;
        closed_transport.phys_param=PhysicsParam(1e-30,0);
        Parcel waiting;waiting.p.mesh_index=0;waiting.p.M=pointcpp<double>(-.015,0);
        waiting.p.t_in_fract=0;std::map<int,double> moved;
        require(closed_transport.infinite_matrix_displacement_step(waiting.p,100,moved,waiting.dv,waiting.calcite,waiting.gypsum),"Closed-segment displacement failed");
        near(waiting.p.t,100,"Closed segment did not wait to physical target");
        near(waiting.p.particle_age,100,"Closed-segment physical age");
        near(waiting.p.chemical_age,0,"Closed-segment waiting fabricated exposure");
        near(waiting.total(),0,"Closed-segment waiting fabricated reaction");
        for(double x: {0.,-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()})
            rejects([&]{ChemicalAgeEnd(0,1,x);});
        rejects([]{ChemicalAgeEnd(-1,1,bref);});rejects([]{ChemicalAgeEnd(0,-1,bref);});
        rejects([]{ChemicalAgeEnd(1e308,1e308,bref/4);});
        rejects([]{ConfigureChemicalAge("unknown",bref,7e7,"custom_delta_v","gypsum",0,0);});
        rejects([]{ConfigureChemicalAge("surface_weighted",bref,7e7,"gypsum_calcite_time_functions","gypsum",0,0);});
        rejects([]{ConfigureChemicalAge("surface_weighted",bref,7e7,"custom_delta_v","gypsum",.01,0);});
        rejects([]{ConfigureChemicalAge("surface_weighted",bref,7e7,"custom_delta_v","calcite",0,0);});
        rejects([]{ConfigureChemicalAge("surface_weighted",0,7e7,"custom_delta_v","gypsum",0,0);});
        rejects([&]{Parcel invalid;invalid.p.chemical_age=std::numeric_limits<double>::quiet_NaN();invalid.step(net,0,1);});
        // Independent physical volume balance including closure truncation.
        const double before=net.meshes[0].aperture,raw=-2*before*.01;
        auto& diagnostics=interval_diag::state();diagnostics.enabled=true;
        diagnostics.clamps.open("chemical_age_clamp_test.csv");diagnostics.clamps<<std::setprecision(17);
        ApplyAccumulatedGeometryChange(net,0,raw,rebuild,logged);
        diagnostics.clamps.close();diagnostics.enabled=false;
        near(net.meshes[0].aperture,0,"Closure guard lost");
        near((net.meshes[0].aperture-before)*.01-raw,before*.01,"Closure correction volume");
        std::ifstream clamp_log("chemical_age_clamp_test.csv");std::string line;std::getline(clamp_log,line);
        std::stringstream fields(line);std::vector<double> recorded;std::string item;
        while(std::getline(fields,item,','))recorded.push_back(std::stod(item));
        require(recorded.size()==8,"Missing raw/clipped volume event");
        near(recorded[3],raw,"Raw negative-aperture increment not recorded");
        near(recorded[7],before*.01,"Truncated volume not recorded");
        std::cout<<"PASS: real accumulator, uniform/half capacity, geometry history/order, copy/remap/reset, relocation/closed policy, finite input and volume closure\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<"FAIL: "<<e.what()<<"\n";return 1;}
}
