#ifndef CHEMICAL_AGE_DIAGNOSTICS_H
#define CHEMICAL_AGE_DIAGNOSTICS_H

// Bounded passive diagnostics: one summary per geometry interval, 64 samples
// per run. Counts of extrapolation refer to residence contributions, not unique
// particles. Relocation gaps have no identifiable physical residence segment.
namespace chemical_age_diag {
struct State {
    std::ofstream summary,samples;
    unsigned long long contributions=0,extrapolated=0,closed=0,gaps=0,resets=0,remaps=0,sample_count=0;
    double max_physical=0,max_chemical=0,min_ratio=std::numeric_limits<double>::infinity(),max_ratio=0;
    double residence=0,exposure=0,gap_seconds=0;
    void init(const std::string& output){
        summary.open(output+"/Output/chemical_age_summary.csv");
        samples.open(output+"/Output/chemical_age_samples.csv");
        summary<<std::setprecision(17)<<"time_s,mode,contributions,extrapolated_contributions,max_physical_age_s,max_chemical_age_s,min_bref_over_b,max_bref_over_b,residence_s,exposure_s,closed_contributions,relocation_gaps,relocation_gap_s,inlet_resets,valid_remaps\n";
        samples<<std::setprecision(17)<<"particle_id,mesh_index,physical_start_s,physical_end_s,chemical_start_s,chemical_end_s,bref_over_b,dt_local_s\n";
    }
    void residence_step(const Particle& p,int mid,double physical_start,double chemical_start,double dt,double ratio){
        ++contributions;
        if(CHEMICAL_FIT_HORIZON>0 && p.chemical_age>CHEMICAL_FIT_HORIZON)++extrapolated;
        max_physical=std::max(max_physical,p.particle_age);
        max_chemical=std::max(max_chemical,p.chemical_age);
        min_ratio=std::min(min_ratio,ratio);max_ratio=std::max(max_ratio,ratio);
        residence+=dt;exposure+=p.chemical_age-chemical_start;
        if(samples.is_open() && sample_count<64){
            samples<<p.no<<","<<mid<<","<<physical_start<<","<<p.particle_age<<","<<chemical_start
                <<","<<p.chemical_age<<","<<ratio<<","<<dt<<"\n";++sample_count;
        }
    }
    void end(double t){
        if(!summary.is_open())return;
        summary<<t<<","<<(USE_SURFACE_WEIGHTED_CHEMICAL_AGE?"surface_weighted":"travel_time")
            <<","<<contributions<<","<<extrapolated<<","<<max_physical<<","<<max_chemical
            <<","<<(contributions?min_ratio:0)<<","<<max_ratio<<","<<residence<<","<<exposure
            <<","<<closed<<","<<gaps<<","<<gap_seconds<<","<<resets<<","<<remaps<<"\n";
        contributions=extrapolated=closed=gaps=resets=remaps=0;
        max_physical=max_chemical=max_ratio=residence=exposure=gap_seconds=0;
        min_ratio=std::numeric_limits<double>::infinity();
    }
};
inline State& state(){static State s;return s;}
struct Guard {
    Guard(const std::string& output){state().init(output);}
    ~Guard(){state().summary.close();state().samples.close();}
};
}
#endif
