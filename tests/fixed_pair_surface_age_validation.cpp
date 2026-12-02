// Exercise the real particle accumulator, using independent long-double F(t).
#include "../src/Transport/Transport.cpp"
#include <functional>
static const double br=1.2047489372293004e-5,vr=.03853617907023;
static const double ga=-1e-7,gb=9e-6,gk=.02,gl=.0008;
static const double ca=1e-7,cb=-3e-6,ck=.02,cl=.001;
static void require(bool p,const char* m){if(!p)throw std::runtime_error(m);}
static void near(double x,long double y,const char* m){
    if(std::fabs((long double)x-y)>2e-24L+3e-12L*std::fabs(y))throw std::runtime_error(m);
}
static void rejects(const std::function<void()>& f){bool bad=false;try{f();}catch(const std::runtime_error&){bad=true;}require(bad,"Invalid configuration accepted");}
static long double gypsum_oracle(long double t){return ga*(-std::expm1(-(long double)gk*t))+gb*(-std::expm1(-(long double)gl*t));}
static long double calcite_oracle(long double t){return ca*(-std::expm1(-(long double)ck*t))+cb*(-std::expm1(-(long double)cl*t));}
static void config(const std::string& mode,double factor=1){
    ResetChemistryParametersToDefaults();
    ConfigureGypsumCalciteTimeFunctions(ca*factor,ck,cb*factor,cl,0,ga*factor,gk,gb*factor,gl,0);
    EnableGypsumCalciteTimeFunctionMode(true);ConfigureMineralVolumeScaling(vr*factor);
    ConfigureChemicalAge(mode,br,7e7,"gypsum_calcite_time_functions","gypsum_calcite",0,0);
}
static NetworkMeshes net(){
    NetworkMeshes n;
    for(int i=0;i<2;++i){FractureMesh m;m.mesh_index=i;m.original_mesh_index=i;m.fracture_index=i;
        m.p_ori=FluxPoint2D(-.02+.01*i,0,i);m.p_tar=FluxPoint2D(-.01+.01*i,0,i+1);
        m.aperture=br/(i+1);m.velocity=.001;n.meshes.push_back(m);}
    return n;
}
struct P {
    Particle p;std::map<int,double> all,c,g;
    P(){p.no=0;p.t=0;p.representative_volume=1e-6;}
    void step(const NetworkMeshes& n,int id,double dt){p.mesh_index=id;AccumulateParticleMineralVolumeChange(p,n,id,dt,all,c,g);p.t+=dt;}
    static double sum(const std::map<int,double>& a){double s=0;for(auto x:a)s+=x.second;return s;}
    double scale(){return p.representative_volume/vr;}
    void check(double exposure){near(sum(g),gypsum_oracle(exposure)*scale(),"Gypsum endpoint difference");near(sum(c),calcite_oracle(exposure)*scale(),"Calcite endpoint difference");near(sum(all),(gypsum_oracle(exposure)+calcite_oracle(exposure))*scale(),"Net mineral sum");}
};
int main(){try{
    auto n=net();
    config("travel_time");P old;old.step(n,0,400);
    config("surface_weighted");P uniform;uniform.step(n,0,400);uniform.check(400);
    near(P::sum(uniform.g),P::sum(old.g),"Uniform opening must preserve gypsum response");
    near(P::sum(uniform.c),P::sum(old.c),"Uniform opening must preserve calcite response");
    P half;half.step(n,1,400);half.check(800);near(half.p.particle_age,400,"Physical clock changed");near(half.p.chemical_age,800,"Half opening exposure");
    half.step(n,1,1e12);near(P::sum(half.g),(ga+gb)*half.scale(),"Gypsum capacity was scaled twice");near(P::sum(half.c),(ca+cb)*half.scale(),"Calcite capacity was scaled twice");
    P split;split.step(n,0,80);split.step(n,0,320);split.check(400);
    near(P::sum(split.all),P::sum(uniform.all),"Residence subdivision did not telescope");
    P changing;changing.step(n,0,100);bool rebuild=false;std::set<int> removed;
    ApplyAccumulatedGeometryChange(n,0,.01*br,rebuild,removed);near(n.meshes[0].aperture,2*br,"Full-opening positive update");
    changing.step(n,0,400);changing.check(300);near(changing.p.particle_age,500,"Physical elapsed time across opening update");
    auto copied=changing.p;copied.mesh_index=17;near(copied.chemical_age,300,"Copy/remapping reset exposure");
    ResetParticleForInlet(copied,1000);near(copied.chemical_age,0,"Reinjection chemical age reset");near(copied.particle_age,0,"Reinjection physical age reset");
    config("surface_weighted",1.7);P scaled;scaled.step(net(),0,400);scaled.check(400);
    near(P::sum(scaled.all),P::sum(uniform.all),"Joint reference volume/amplitude scaling changed parcel response");
    config("surface_weighted");P closed;auto z=net();z.meshes[0].aperture=0;closed.step(z,0,30);
    near(P::sum(closed.g),0,"Closed-segment gypsum reaction");near(P::sum(closed.c),0,"Closed-segment calcite reaction");near(closed.p.chemical_age,0,"Closed-segment artificial exposure");
    config("surface_weighted");
    ConfigureGypsumCalciteTimeFunctions(-ga,gk,-gb,gl,0,ga,gk,gb,gl,0);
    P cancelled;cancelled.step(net(),0,400);
    near(P::sum(cancelled.all),0,"Equal opposite reactions must leave net opening unchanged");
    require(P::sum(cancelled.g)>0 && P::sum(cancelled.c)<0,"Net-zero reaction lost separate mineral ledgers");
    near(P::sum(cancelled.g),-P::sum(cancelled.c),"Opposite mineral balance");
    config("surface_weighted");
    auto saturated=ComputeGypsumCalciteParticleSegmentMineralVolumeChange(1e308,1e308,1e-6,br);
    require(std::isfinite(saturated.total_volume),"Saturated evaluation lost finiteness");
    rejects([]{ComputeGypsumCalciteParticleSegmentMineralVolumeChange(2,1,1e-6,br);});
    rejects([]{ComputeGypsumCalciteParticleSegmentMineralVolumeChange(0,1,-1,br);});
    rejects([]{ConfigureChemicalAge("surface_weighted",br,7e7,"gypsum_calcite_time_functions","gypsum",0,0);});
    rejects([]{ConfigureChemicalAge("surface_weighted",br,7e7,"gypsum_calcite_time_functions","gypsum_calcite",.1,0);});
    EnableCoScalingResponseSurfaceMode(true);
    rejects([]{ConfigureChemicalAge("surface_weighted",br,7e7,"coscaling","gypsum_calcite",0,0);});
    config("surface_weighted");FIXED_CALCITE_LINEAR_RATE=1e-10;
    rejects([]{ConfigureChemicalAge("surface_weighted",br,7e7,"gypsum_calcite_time_functions","gypsum_calcite",0,0);});
    config("surface_weighted");FIXED_CALCITE_FAST1_AMPLITUDE=std::numeric_limits<double>::quiet_NaN();
    rejects([]{ConfigureChemicalAge("surface_weighted",br,7e7,"gypsum_calcite_time_functions","gypsum_calcite",0,0);});
    config("surface_weighted");auto& s=screen::state();s.enabled=true;s.tracer=false;s.rows.assign(2,screen::Row());s.lookup={0,1};
    P observed;observed.step(net(),1,200);
    near(s.rows[1].mineral_gypsum,P::sum(observed.g),"Stable observer gypsum ledger");near(s.rows[1].mineral_calcite,P::sum(observed.c),"Stable observer calcite ledger");
    auto ledger_net=net();ApplyAccumulatedGeometryChange(ledger_net,1,P::sum(observed.all),rebuild,removed);
    near((ledger_net.meshes[1].aperture-br/2)*.01,P::sum(observed.all),"Net mineral-to-full-opening conservation");
    near(s.rows[1].dv,s.rows[1].mineral_gypsum+s.rows[1].mineral_calcite,"Observer net/component sum");s.enabled=false;
    std::cout<<"PASS: fixed equal-A/V pair, common chemical age, both signed responses, telescoping/capacity, opening history, reset, joint normalization, closed/invalid states, stable mineral ledgers and full-opening conservation\n";
    return 0;
}catch(const std::exception& e){std::cerr<<"FAIL: "<<e.what()<<"\n";return 1;}}
