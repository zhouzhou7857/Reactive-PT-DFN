#ifndef INTERVAL_DIAGNOSTICS_H
#define INTERVAL_DIAGNOSTICS_H
// Passive observations only. The independent stopping limit is checked at
// existing update boundaries; it never shortens a numerical step.
namespace interval_diag {
inline double stop_time(const Parameters& p,double dt){
    const char* v=std::getenv("RST_T_STOP");
    if(!v||!*v){
        const char* legacy=std::getenv("RST_BENCHMARK_LEGACY_FINAL_STEP");
        if(legacy && std::string(legacy)=="1"){
            if(p.t_max!=100000 || p.t_injection!=100000 || p.reaction_dt!=10 || dt!=10
                    || p.porosity!=0 || p.Dm!=1e-30 || (p.nb_part!=10000 && p.nb_part!=100000))
                throw std::runtime_error("Legacy final step is restricted to the archived ceq15 benchmark numerical configuration");
            return p.t_max+p.reaction_dt;
        }
        return p.t_max;
    }
    char* end=nullptr;double t=std::strtod(v,&end);
    if(!end||*end||!std::isfinite(t)||t<=0||t>p.t_max)
        throw std::runtime_error("Invalid independent RST_T_STOP");
    double steps=t/dt;
    if(std::fabs(steps-std::round(steps))>1e-8*std::max(1.,std::fabs(steps)))
        throw std::runtime_error("RST_T_STOP must be an existing update boundary; no output-induced substeps");
    return t;
}
struct State {
    bool enabled=false,finished=false;

    bool lean=false;
    std::vector<unsigned char> audit_seen;
    std::vector<double> geometry_correction;
    unsigned long long first_count=0,reset_count=0,injection_errors=0,nonfinite=0,raw_updates=0,clamp_count=0,overshoot_total=0;
    double spacing=0,transport_dt=0,q_begin=0,max_schedule_error=0,max_parcel_relative_error=0,max_reset_lag=0;
    double max_raw_residual=0,sum_raw_residual=0,sum_abs_raw_residual=0,raw_signed_volume=0;
    double worst_continuing=0,worst_t=0;int worst_sid=-1;
    std::vector<std::array<double,4>> worst_events;
    void online_finish(){
        if(!lean)return;
        std::ofstream a(root+"/online_audit.csv");a<<std::setprecision(17)<<"metric,value\n";
        a<<"first_count,"<<first_count<<"\n";
        a<<"reset_count,"<<reset_count<<"\n";
        a<<"injection_errors,"<<injection_errors<<"\n";
        a<<"nonfinite,"<<nonfinite<<"\n";
        a<<"raw_updates,"<<raw_updates<<"\n";
        a<<"clamp_count,"<<clamp_count<<"\n";
        a<<"overshoot_total,"<<overshoot_total<<"\n";
        a<<"spacing,"<<spacing<<"\n";
        a<<"max_schedule_error,"<<max_schedule_error<<"\n";
        a<<"max_parcel_relative_error,"<<max_parcel_relative_error<<"\n";
        a<<"max_reset_lag,"<<max_reset_lag<<"\n";
        a<<"max_raw_residual,"<<max_raw_residual<<"\n";
        a<<"sum_raw_residual,"<<sum_raw_residual<<"\n";
        a<<"sum_abs_raw_residual,"<<sum_abs_raw_residual<<"\n";
        a<<"raw_signed_volume,"<<raw_signed_volume<<"\n";
        a<<"worst_continuing,"<<worst_continuing<<"\n";
        a<<"worst_t,"<<worst_t<<"\n";
        a<<"worst_sid,"<<worst_sid<<"\n";

        std::ofstream g(root+"/geometry_corrections.csv");g<<std::setprecision(17)<<"segment_id,geometry_correction_m3\n";
        for(size_t i=0;i<geometry_correction.size();i++)if(geometry_correction[i]!=0)g<<i<<","<<geometry_correction[i]<<"\n";
        std::ofstream w(root+"/worst_continuing_changes.csv");w<<std::setprecision(17)<<"relative_change,time_s,segment_id,length_m\n";
        for(auto e:worst_events)w<<e[0]<<","<<e[1]<<","<<e[2]<<","<<e[3]<<"\n";
    }

    double begin_t=0,processing_time=0,field_every=1e6,last_field=-1,flow_seconds=0,step_flow_seconds=0,stop=0;
    int step=0,flow_calls=0,overshoots=0,event_pairs=0;
    std::vector<screen::Row> before;
    std::vector<int> critical;
    std::ofstream updates,injections,sections,changes,overshoot,clamps;
    std::string root;
    std::chrono::steady_clock::time_point step_start;
    void init(const Parameters& p,double dt){
        const char* on=std::getenv("RST_INTERVAL_DIAGNOSTICS");
        enabled=on&&std::string(on)=="1"&&screen::state().enabled&&!screen::state().tracer;
        if(!enabled)return;
        root=screen::state().root;stop=stop_time(p,dt);
        lean=screen::state().endpoint_only;
        if(lean){audit_seen.assign(p.nb_part,0);geometry_correction.assign(screen::state().rows.size(),0);spacing=p.t_injection/p.nb_part;transport_dt=p.reaction_dt;}
        const char* every=std::getenv("RST_INTERVAL_FIELD_EVERY");if(every)field_every=std::atof(every);
        if(field_every<=0)throw std::runtime_error("Invalid diagnostic field interval");
        const char* ids=std::getenv("RST_INTERVAL_CRITICAL_SIDS");
        std::stringstream stream(ids?ids:"258,992,279,238,469,901,467,818,869,904");std::string item;
        while(std::getline(stream,item,','))critical.push_back(std::stoi(item));
        updates.open(root+"/updates.csv");updates<<std::setprecision(17);
        updates<<"step,time_before_s,time_after_s,actual_interval_s,Q_before_m3_s,Q_after_m3_s,Q_relative_change,precipitation_step_m3,precipitation_cumulative_m3,inlet_precipitation_step_m3,interior_precipitation_step_m3,outlet_precipitation_step_m3,max_relative_aperture_change,max_continuing_active_relative_aperture_change,dissipation_weighted_relative_aperture_change,transport_weighted_relative_aperture_change,max_change_segment,max_change_before_b_m,max_change_after_b_m,status_changed_segments,mineral_closed_segments,velocity_closed_segments,pruned_segments,planned_particles_released,cumulative_injected_parcel_m3,cumulative_flow_integral_m3,active_void_volume_m3,hydraulic_solve_s,step_wall_s,overshoot_count,connected";
        for(int id:critical)updates<<",b_sid"<<id<<"_m";
        for(int k=0;k<6;k++)updates<<",rng"<<k;
        updates<<"\n";
        injections.open(root+"/injections.csv");injections<<std::setprecision(17)<<"particle_id,scheduled_injection_s,processing_update_start_s,representative_volume_m3,segment_id\n";
        sections.open(root+"/channel_shares.csv");sections<<std::setprecision(17)<<"time_s,section,dominant_physical_id,dominant_share,Q_forward_m3_s,previous_dominant_physical_id,previous_dominant_current_share,dominant_changed\n";
        changes.open(root+"/state_events.csv");changes<<std::setprecision(17)<<"interval_start_s,interval_end_s,segment_id,physical_id,old_status,new_status,old_cause,new_cause,b_before_m,b_after_m\n";
        overshoot.open(root+"/overshoots.csv");overshoot<<std::setprecision(17)<<"interval_start_s,segment_id,b_before_m,raw_delta_b_m,unclamped_b_m,existing_rule_b_after_m\n";
        clamps.open(root+"/geometry_clamps.csv");clamps<<std::setprecision(17)
            <<"interval_start_s,segment_id,b_before_m,raw_delta_v_m3,unclamped_b_m,b_after_m,applied_delta_v_m3,geometry_correction_m3\n";
        std::ofstream config(root+"/interval_configuration.csv");
        config<<std::setprecision(17)<<"T_plan_s,Np_plan,injection_spacing_s,geometry_interval_s,t_stop_s,field_interval_s,transport_interval_s\n"<<p.t_max<<","<<p.nb_part<<","<<p.t_injection/p.nb_part<<","<<dt<<","<<stop<<","<<field_every<<","<<p.reaction_dt<<"\n";
        screen::state().save("t0",0,"actual_update_initial",true,screen::state().rows);last_field=0;
    }
    void begin(double t){
        if(!enabled)return;
        begin_t=t;processing_time=t;before=screen::state().rows;step_flow_seconds=0;
        if(lean)q_begin=screen::state().flux(false,before);overshoots=0;
        step_start=std::chrono::steady_clock::now();
    }
    void injection(const Particle& p){
        if(!enabled)return;
        
        if(lean){
            if(p.no<0||p.no>=(int)audit_seen.size()){injection_errors++;return;}
            bool first=!audit_seen[p.no];
            if(first){
                if(p.no!=(int)first_count)injection_errors++;
                first_count++;audit_seen[p.no]=1;
                double err=std::fabs(p.t_injection-p.no*spacing);max_schedule_error=std::max(max_schedule_error,err);
                if(err>1e-7 || p.t_injection<processing_time-1e-7 || p.t_injection>=processing_time+transport_dt)injection_errors++;
            }else{reset_count++;max_reset_lag=std::max(max_reset_lag,processing_time-p.t_injection);}
            double expected=q_begin*spacing;
            if(!std::isfinite(p.representative_volume)||expected<=0){nonfinite++;}
            else max_parcel_relative_error=std::max(max_parcel_relative_error,std::fabs(p.representative_volume/expected-1));
            return;
        }
        injections<<p.no<<","<<p.t_injection<<","<<processing_time<<","<<p.representative_volume<<","<<screen::state().sid(p.mesh_index)<<"\n";
    }
    void raw_change(int mid,double b,double db,double result,double dv,double area){
        if(!enabled)return;
        
        if(lean){
            raw_updates++;raw_signed_volume+=dv;
            if(!std::isfinite(b)||!std::isfinite(db)||!std::isfinite(result)||!std::isfinite(dv)||!std::isfinite(area)){nonfinite++;}
            double correction=(result-(b+db))*area;
            double residual=(result-b)*area-dv-correction;
            max_raw_residual=std::max(max_raw_residual,std::fabs(residual));
            sum_raw_residual+=residual;sum_abs_raw_residual+=std::fabs(residual);
            if(result!=b+db){clamp_count++;int sid=screen::state().sid(mid);if(sid>=0)geometry_correction[sid]+=correction;}
            if(b+db<0)overshoot_total++;
        }
        if(b+db<0){overshoots++;overshoot<<begin_t<<","<<screen::state().sid(mid)<<","<<b<<","<<db<<","<<b+db<<","<<result<<"\n";}
        if(result!=b+db)clamps<<begin_t<<","<<screen::state().sid(mid)<<","<<b<<","<<dv<<","<<b+db<<","<<result
            <<","<<(result-b)*area<<","<<(result-(b+db))*area<<"\n";
    }
    void flow(double seconds){if(enabled){step_flow_seconds+=seconds;flow_seconds+=seconds;flow_calls++;}}
    void end(double t,const RngStream_a& rng,int released,bool connected){
        if(!enabled)return;
        auto& s=screen::state();const auto& after=s.rows;
        double qb=s.flux(false,before),qa=connected?s.flux(false,after):0;
        double dv=0,cum=0,regions[3]={0,0,0},maxrel=0,maxcontinuing=0,wd=0,wt=0,sumd=0,sumt=0,voidv=0;
        int maxsid=-1,count=0,counts[5]={0,0,0,0,0};
        for(size_t i=0;i<after.size();i++){
            const auto& a=before[i];const auto& b=after[i];
            double l=std::hypot(a.x2-a.x1,a.y2-a.y1),inc=std::max(-(b.dv-a.dv),0.);
            dv+=inc;cum+=std::max(-b.dv,0.);counts[b.status]++;
            // Split each physical segment at region boundaries, without altering geometry.
            double lo=std::min(a.x1,a.x2),hi=std::max(a.x1,a.x2),span=hi-lo;
            const double edges[4]={-.05,-.03,.03,.05};
            for(int k=0;k<3;k++){
                double fraction=span>0?std::max(0.,std::min(hi,edges[k+1])-std::max(lo,edges[k]))/span:((lo>=edges[k]&&lo<edges[k+1])?1.:0.);
                regions[k]+=fraction*inc;
            }
            
            if(lean){
                if(!std::isfinite(b.b)||!std::isfinite(b.v)||!std::isfinite(b.dv))nonfinite++;
                if(a.status==1 && b.status==1 && a.b>0){
                    double rel=std::fabs(b.b-a.b)/a.b;
                    if(rel>worst_continuing){worst_continuing=rel;worst_t=t;worst_sid=(int)i;}
                    if(worst_events.size()<20 || rel>worst_events.back()[0]){
                        worst_events.push_back({{rel,t,double(i),l}});
                        std::sort(worst_events.begin(),worst_events.end(),[](const std::array<double,4>& x,const std::array<double,4>& y){return x[0]>y[0];});
                        if(worst_events.size()>20)worst_events.resize(20);
                    }
                }
            }
            if(b.status==1)voidv+=l*b.b;
            if(a.status==1&&a.b>0){
                double rel=std::fabs(b.b-a.b)/a.b,d=l*a.v*a.v/a.b,w=l*std::fabs(a.b*a.v);
                if(rel>maxrel){maxrel=rel;maxsid=(int)i;}
                if(b.status==1)maxcontinuing=std::max(maxcontinuing,rel);
                wd+=d*rel;sumd+=d;wt+=w*rel;sumt+=w;
            }
            if(a.status!=b.status||a.cause!=b.cause){
                count++;changes<<begin_t<<","<<t<<","<<i<<","<<a.physical<<","<<a.status<<","<<b.status<<","<<a.cause<<","<<b.cause<<","<<a.b<<","<<b.b<<"\n";
            }
        }
        double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-step_start).count();
        updates<<++step<<","<<begin_t<<","<<t<<","<<t-begin_t<<","<<qb<<","<<qa<<","<<(qb!=0?qa/qb-1:0)<<","<<dv<<","<<cum<<","<<regions[0]<<","<<regions[1]<<","<<regions[2]<<","<<maxrel<<","<<maxcontinuing<<","<<(sumd>0?wd/sumd:0)<<","<<(sumt>0?wt/sumt:0)<<","<<maxsid<<","<<(maxsid>=0?before[maxsid].b:0)<<","<<(maxsid>=0?after[maxsid].b:0)<<","<<count<<","<<counts[2]<<","<<counts[3]<<","<<counts[4]<<","<<released<<","<<s.parcel_sum<<","<<s.cum_water<<","<<voidv<<","<<step_flow_seconds<<","<<wall<<","<<overshoots<<","<<connected;
        for(int id:critical)updates<<","<<(id>=0&&id<(int)after.size()?after[id].b:0);
        unsigned long seed[6];rng.GetState(seed);for(int k=0;k<6;k++)updates<<","<<seed[k];updates<<"\n";
        for(int c=0;c<5;c++){
            auto old=s.section(c,before),now=s.section(c,after);double total=0,best=0,oldbest=0;int top=-1,prev=-1;
            for(auto kv:old)if(kv.second>oldbest){oldbest=kv.second;prev=kv.first;}
            for(auto kv:now){total+=kv.second;if(kv.second>best){best=kv.second;top=kv.first;}}
            sections<<t<<","<<c<<","<<top<<","<<(total>0?best/total:0)<<","<<total<<","<<prev<<","<<(total>0?now[prev]/total:0)<<","<<(top!=prev)<<"\n";
        }
        if(t-last_field+1e-7>=field_every||t+1e-7>=stop||!connected){
            s.save("t"+std::to_string((long long)llround(t)),t,"actual_update",connected,after);last_field=t;
        }
        if(count>0 && (t-begin_t>=1e4||event_pairs<100)){
            std::string id="interval_event"+std::to_string(event_pairs++);
            s.save(id+"_pre",begin_t,"state_event_pre",true,before);
            s.save(id+"_post",t,"state_event_post",connected,after);
        }
        if(step%1000==0||t+1e-7>=stop){updates.flush();injections.flush();sections.flush();changes.flush();}
    }
    void finish(){
        if(!enabled)return;
        std::ofstream out(root+"/interval_timing.csv");out<<std::setprecision(17)<<"updates,hydraulic_solve_calls,hydraulic_solve_s,t_stop_s\n"<<step<<","<<flow_calls<<","<<flow_seconds<<","<<stop<<"\n";
        online_finish();
        updates.close();injections.close();sections.close();changes.close();overshoot.close();clamps.close();enabled=false;
    }
};
inline State& state(){static State s;return s;}
struct Guard {Guard(const Parameters& p,double dt){state().init(p,dt);}~Guard(){state().finish();}};
}
#endif
