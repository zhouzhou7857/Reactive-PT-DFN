#ifndef SCREEN_OBSERVER_H
#define SCREEN_OBSERVER_H
// Read-only campaign instrumentation. No random draws, particle/mesh mutation,
// chemistry, topology, flow, or stopping-rule changes are made here.
#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <sys/stat.h>
#include <limits>
extern std::map<std::pair<long long,long long>,double> production_last_heads;
namespace screen {
struct Row {
    int physical, status, cause;
    double physical_b=0,mineral_calcite=0,mineral_gypsum=0;
    double x1,y1,x2,y2,b0,b,v,dv,parcel,h1=std::numeric_limits<double>::quiet_NaN(),h2=std::numeric_limits<double>::quiet_NaN();
    Row():physical(0),status(0),cause(0),b(0),v(0),dv(0),parcel(0){}
};
typedef std::array<long long,4> Key;
inline Key key(double x1,double y1,double x2,double y2){
    std::array<long long,2> a={{llround(x1*1e10),llround(y1*1e10)}};
    std::array<long long,2> b={{llround(x2*1e10),llround(y2*1e10)}};
    if(b<a)std::swap(a,b);
    return {{a[0],a[1],b[0],b[1]}};
}
struct State {
    bool endpoint_only=std::getenv("RST_ENDPOINT_ONLY") && std::string(std::getenv("RST_ENDPOINT_ONLY"))=="1";
    bool enabled=false,tracer=false,ok=false,first_closure=false;
    int n=0,nphys=0,words=0,next=0,event_count=0;
    double T=0,prev_time=0,q0=0,prev_q=0,cum_water=0,parcel_sum=0;
    std::string root,reason="aborted_before_normal_return";
    std::vector<Row> rows,previous;
    std::map<Key,int> index;
    std::map<int,int> mesh_sid;
    std::vector<int> lookup,last_phys,last_sid;
    std::vector<unsigned char> particle_state;
    std::vector<uint64_t> seen,visits,transitions;
    std::vector<double> max_times;
    uint64_t reinjections=0,arrival_count=0;
    std::ofstream global,manifest,events,arrivals,paths,compact,arrival_records;
    bool production=false,save_all=false;
    std::vector<double> path_lengths;
    std::vector<uint64_t> segment_seen,segment_visits;
    std::map<std::pair<int,int>,uint64_t> segment_transitions;
    int segment_words=0;
    double first_parcel_sum=0,reset_parcel_sum=0;
    void distance(int id,double length){if(enabled&&tracer&&id>=0&&id<n)path_lengths[id]+=length;}
    void compact_save(double t){
        if(!save_all)return;
        compact.write(reinterpret_cast<const char*>(&t),sizeof(t));
        for(const auto& a:rows){
            double d[7]={a.b,a.v,a.dv,a.h1,a.h2,double(a.status),double(a.cause)};
            compact.write(reinterpret_cast<const char*>(d),sizeof(d));
        }
    }
    std::array<int,5> prev_top;
    std::array<double,5> event_time;
    std::chrono::steady_clock::time_point start;
    void init(const NetworkMeshes& net,const Parameters& p){
        const char* path=std::getenv("RST_SCREEN_INDEX");
        if(!path || !*path)return;
        enabled=true;tracer=(std::getenv("RST_SCREEN_TRACER") && std::string(std::getenv("RST_SCREEN_TRACER"))=="1");
        root=p.code_path+"/Output/screen";mkdir(root.c_str(),0755);
        production=std::getenv("RST_PRODUCTION_OBSERVER")&&std::string(std::getenv("RST_PRODUCTION_OBSERVER"))=="1";
        save_all=production&&!tracer&&std::getenv("RST_SAVE_ALL_FIELDS")&&std::string(std::getenv("RST_SAVE_ALL_FIELDS"))=="1";
        T=p.t_max;n=p.nb_part;start=std::chrono::steady_clock::now();
        std::ifstream in(path);int sid,fid;double x1,y1,x2,y2,b;
        while(in>>sid>>fid>>x1>>y1>>x2>>y2>>b){
            if(sid!=(int)rows.size())throw std::runtime_error("observer index is not contiguous");
            Row r;r.physical=fid;r.x1=x1;r.y1=y1;r.x2=x2;r.y2=y2;r.b0=b;r.b=b;r.physical_b=b;
            rows.push_back(r);index[key(x1,y1,x2,y2)]=sid;nphys=std::max(nphys,fid+1);
        }
        if(rows.empty())throw std::runtime_error("empty observer index");
        remap(net);capture(net);
        if(production){
            particle_state.assign(n,0);
            std::ofstream graph(root+"/fixed_active_connectivity.csv");
            graph<<"segment_id,node1,node2\n";
            for(const auto& m:net.meshes){
                int s=this->sid(m.mesh_index);if(s<0)continue;
                double d=std::hypot(m.p_ori.p.x()-rows[s].x1,m.p_ori.p.y()-rows[s].y1);
                graph<<s<<","<<(d<1e-9?m.p_ori.index:m.p_tar.index)<<","<<(d<1e-9?m.p_tar.index:m.p_ori.index)<<"\n";
            }
        }
        if(save_all)compact.open(root+"/actual_fields.f64",std::ios::binary);
        manifest.open((root+"/snapshots.csv").c_str());
        manifest<<"id,reaction_time_s,kind,connected\n"<<std::setprecision(17);
        events.open((root+"/events.csv").c_str());
        events<<"time_s,type,section,old_physical,new_physical,share_margin,saved_pair\n"<<std::setprecision(17);
        if(tracer){
            words=(nphys+63)/64;
            path_lengths.assign(n,0);segment_words=(rows.size()+63)/64;
            if(production){segment_seen.assign((size_t)n*segment_words,0);segment_visits.assign(rows.size(),0);arrival_records.open(root+"/arrival_records.f64",std::ios::binary);}
            seen.assign((size_t)n*words,0);visits.assign(nphys,0);transitions.assign(nphys*nphys,0);
            last_phys.assign(n,-1);last_sid.assign(n,-1);particle_state.assign(n,0);max_times.assign(n,0);
            arrivals.open((root+"/arrival_times.f64").c_str(),std::ios::binary);
            paths.open((root+"/representative_paths.csv").c_str());
            paths<<"particle_id,tau_s,segment_id,physical_id,x_m,y_m,event\n"<<std::setprecision(17);
            save("frozen",0,"frozen_flow",true,rows);
        }else{
            global.open((root+"/global.csv").c_str());
            global<<"reaction_time_s,Qin_m3_s,Qout_m3_s,Q_ratio,cumulative_injected_flow_integral_m3,cumulative_injected_parcel_m3,signed_mineral_m3,precipitation_m3,active_segments,mineral_closed_segments,velocity_closed_segments,pruned_segments,initial_excluded_segments,closed_length_m,active_void_volume_m3,min_active_aperture_m,wall_s\n"<<std::setprecision(17);
            prev_top.fill(-1);event_time.fill(-T);
            tick(net,0,true);
        }
    }
    void remap(const NetworkMeshes& net){
        if(!enabled)return;
        mesh_sid.clear();int mx=0;
        for(const auto& m:net.meshes){
            auto it=index.find(key(m.p_ori.p.x(),m.p_ori.p.y(),m.p_tar.p.x(),m.p_tar.p.y()));
            if(it==index.end())throw std::runtime_error("runtime mesh absent from stable geometry index");
            mesh_sid[m.mesh_index]=it->second;mx=std::max(mx,m.mesh_index);
        }
        lookup.assign(mx+1,-1);for(auto kv:mesh_sid)lookup[kv.first]=kv.second;
    }
    int sid(int mid)const{return mid>=0 && mid<(int)lookup.size()?lookup[mid]:-1;}
    void capture(const NetworkMeshes& net){
        for(auto& r:rows){if(r.status==1)r.status=4;r.v=0;r.h1=r.h2=std::numeric_limits<double>::quiet_NaN();}
        for(const auto& m:net.meshes){
            int s=this->sid(m.mesh_index);if(s<0)continue;Row& r=rows[s];
            r.b=m.aperture;
            r.status=m.aperture>0?1:(r.cause==1?2:3);
            double d=std::hypot(m.p_ori.p.x()-r.x1,m.p_ori.p.y()-r.y1);
            r.v=(d<1e-9?1:-1)*m.velocity;
            auto a=production_last_heads.find({llround(r.x1*1e10),llround(r.y1*1e10)});
            auto b=production_last_heads.find({llround(r.x2*1e10),llround(r.y2*1e10)});
            if(a!=production_last_heads.end())r.h1=a->second;
            if(b!=production_last_heads.end())r.h2=b->second;
            if(m.aperture<=0)r.v=0;
        }
    }
    void mineral(int mid,double dv,double bnew){
        if(!enabled || tracer)return;int s=sid(mid);if(s<0)return;
        rows[s].dv+=dv;rows[s].b=bnew;rows[s].physical_b=bnew;
        if(bnew==0){rows[s].cause=1;rows[s].status=2;}
    }
    void mineral_components(int mid,double calcite,double gypsum){
        if(!enabled || tracer)return;
        int s=sid(mid);if(s<0)throw std::runtime_error("Mineral contribution absent from fixed segment index");
        rows[s].mineral_calcite+=calcite;rows[s].mineral_gypsum+=gypsum;
    }
    void cutoff(int mid){
        if(!enabled || tracer)return;int s=sid(mid);if(s<0)return;
        if(rows[s].cause==0)rows[s].cause=2;
        rows[s].b=0;rows[s].status=(rows[s].cause==1?2:3);
    }
    void injection(const Particle& p){
        if(!enabled)return;
        if(!tracer){
            parcel_sum+=p.representative_volume;
            if(production&&p.no>=0&&p.no<n){
                if(particle_state[p.no]){reinjections++;reset_parcel_sum+=p.representative_volume;}
                else first_parcel_sum+=p.representative_volume;
                particle_state[p.no]=1;
            }
            return;
        }
        if(p.no<0||p.no>=n)return;
        if(particle_state[p.no])reinjections++;
        particle_state[p.no]=1;enter(p);
    }
    void pathpoint(const Particle& p,int s,const char* type){
        int stride=std::max(1,n/64);
        if(p.no<0||p.no%stride||p.no/stride>=64)return;
        paths<<p.no<<","<<p.t<<","<<s<<","<<(s>=0?rows[s].physical:-1)<<","<<p.M.i<<","<<p.M.j<<","<<type<<"\n";
    }
    void enter(const Particle& p){
        if(!enabled||!tracer||p.no<0||p.no>=n)return;
        int s=sid(p.mesh_index);if(s<0)return;
        max_times[p.no]=std::max(max_times[p.no],p.t);
        if(last_sid[p.no]==s)return;
        int f=rows[s].physical;
        if(production){
            size_t w=(size_t)p.no*segment_words+s/64;uint64_t bit=uint64_t(1)<<(s%64);
            if(!(segment_seen[w]&bit)){segment_seen[w]|=bit;segment_visits[s]++;}
            if(last_sid[p.no]>=0)segment_transitions[{last_sid[p.no],s}]++;
        }
        if(last_phys[p.no]!=f){
            if(last_phys[p.no]>=0)transitions[last_phys[p.no]*nphys+f]++;
            size_t w=(size_t)p.no*words+f/64;uint64_t bit=uint64_t(1)<<(f%64);
            if(!(seen[w]&bit)){seen[w]|=bit;visits[f]++;}
        }
        last_phys[p.no]=f;last_sid[p.no]=s;pathpoint(p,s,"entry");
    }
    void arrival(const Particle& p){
        if(!enabled||p.no<0||p.no>=n)return;
        if(!tracer){if(production)particle_state[p.no]=2;return;}
        double tau=p.t;
        if(production){double d[3]={double(p.no),tau,path_lengths[p.no]};arrival_records.write(reinterpret_cast<const char*>(d),sizeof(d));}arrivals.write(reinterpret_cast<const char*>(&tau),sizeof(tau));
        arrival_count++;particle_state[p.no]=2;max_times[p.no]=std::max(max_times[p.no],tau);
        pathpoint(p,sid(p.mesh_index),"arrival");
    }
    void outcomes(const std::vector<Particle>& parts){
        if(!enabled||!tracer)return;
        for(const auto& p:parts){if(p.no<0||p.no>=n)continue;
            if(p.t>=0 && std::isfinite(p.t))max_times[p.no]=std::max(max_times[p.no],p.t);
            if(p.t==-1 && particle_state[p.no]!=2)particle_state[p.no]=3;
        }
    }
    double flux(bool outlet,const std::vector<Row>& r)const{
        double q=0;
        for(const auto& a:r){if(a.status!=1)continue;
            if(!outlet){if(std::fabs(a.x1+.05)<1e-9)q+=a.b*a.v;if(std::fabs(a.x2+.05)<1e-9)q-=a.b*a.v;}
            else{if(std::fabs(a.x2-.05)<1e-9)q+=a.b*a.v;if(std::fabs(a.x1-.05)<1e-9)q-=a.b*a.v;}
        }return q;
    }
    std::map<int,double> section(int c,const std::vector<Row>& r)const{
        std::map<int,double> f;double x=-.05+.1*(.1+.2*c);
        for(const auto& a:r){
            if(a.status!=1||a.x1==a.x2)continue;
            // Half-open interval: each physical channel at an exact split node counted once.
            if(!(std::min(a.x1,a.x2)<=x && x<std::max(a.x1,a.x2)))continue;
            double q=a.b*a.v*(a.x2>a.x1?1:-1);if(q>0)f[a.physical]+=q;
        }return f;
    }
    void save(const std::string& id,double t,const std::string& kind,bool connected,const std::vector<Row>& r){
        if(endpoint_only && id!="endpoint" && id!="t0" && id!="frozen" && !(std::getenv("RST_PAPER_SNAPSHOTS") && std::string(std::getenv("RST_PAPER_SNAPSHOTS"))=="1" && id.compare(0,8,"snapshot")==0))return;
        std::ofstream out((root+"/"+id+".csv").c_str());out<<std::setprecision(17);
        out<<"segment_id,physical_id,b0_m,b_m,velocity_along_index_m_s,status,closure_cause,signed_mineral_m3,positive_precipitation_m3,physical_b_m,calcite_signed_m3,gypsum_signed_m3\n";
        for(size_t i=0;i<r.size();i++){const Row& a=r[i];
            out<<i<<","<<a.physical<<","<<a.b0<<","<<a.b<<","<<a.v<<","<<a.status<<","<<a.cause<<","<<a.dv<<","<<std::max(-a.dv,0.)<<","<<a.physical_b<<","<<a.mineral_calcite<<","<<a.mineral_gypsum<<"\n";
        }
        manifest<<id<<","<<t<<","<<kind<<","<<(connected?1:0)<<"\n";manifest.flush();
    }
    void event(const char* type,int c,int old,int top,double margin,double t,bool connected){
        bool saved=event_count<3 || std::string(type)=="first_mineral_closure";
        events<<t<<","<<type<<","<<c<<","<<old<<","<<top<<","<<margin<<","<<saved<<"\n";events.flush();
        if(saved){std::string label="event"+std::to_string(event_count++);
            save(label+"_pre",prev_time,std::string(type)+"_pre",true,previous);
            save(label+"_post",t,std::string(type)+"_post",connected,rows);
        }
    }
    void tick(const NetworkMeshes& net,double t,bool connected){
        if(!enabled||tracer)return;
        if(!connected && !previous.empty())save("last_valid_state",prev_time,"last_valid_before_disconnection",true,previous);
        capture(net);
        double q=connected?flux(false,rows):0,qo=connected?flux(true,rows):0;
        if(t==0)q0=q;
        cum_water+=prev_q*(t-prev_time);
        double signedv=0,precip=0,closed_length=0,voidv=0,minb=1e100;
        int counts[5]={0,0,0,0,0};
        for(const auto& a:rows){signedv+=a.dv;precip+=std::max(-a.dv,0.);counts[a.status]++;
            double length=std::hypot(a.x2-a.x1,a.y2-a.y1);
            if(a.status==2||a.status==3)closed_length+=length;
            if(a.status==1){voidv+=a.b*length;minb=std::min(minb,a.b);}
        }
        double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        compact_save(t);
        global<<t<<","<<q<<","<<qo<<","<<(q0>0?q/q0:0)<<","<<cum_water<<","<<parcel_sum<<","<<signedv<<","<<precip<<","<<counts[1]<<","<<counts[2]<<","<<counts[3]<<","<<counts[4]<<","<<counts[0]<<","<<closed_length<<","<<voidv<<","<<(minb<1e99?minb:0)<<","<<wall<<"\n";
        if(t>0 && counts[2]>0 && !first_closure){first_closure=true;event("first_mineral_closure",-1,-1,-1,0,t,connected);}
        for(int c=0;c<5;c++){
            auto f=section(c,rows);double total=0,best=0;int top=-1;
            for(auto kv:f){total+=kv.second;if(kv.second>best){best=kv.second;top=kv.first;}}
            if(top>=0&&prev_top[c]>=0&&top!=prev_top[c]&&total>0){
                double old=f[prev_top[c]],margin=(best-old)/total;
                if(margin>=.05 && t-event_time[c]>=.01*T){
                    event("dominant_channel_handover",c,prev_top[c],top,margin,t,connected);event_time[c]=t;
                }
            }
            // Retain the previous dominant until a 5 percentage-point handover;
            // avoids deleting the old identity on a near-equality crossing.
            if(prev_top[c]<0 || (top>=0&&total>0&&(best-f[prev_top[c]])/total>=.05))prev_top[c]=top;
        }
        while(next<=10 && t+1e-7>=T*next/10){
            save("snapshot"+std::to_string(next),t,"scheduled",connected,rows);next++;
        }
        previous=rows;prev_time=t;prev_q=q;
    }
    void stop(const NetworkMeshes& net,double t,const std::string& why){
        if(!enabled||tracer)return;
        reason=why;
        if(!previous.empty())save("last_valid_state",prev_time,"last_valid_before_stop",prev_q>0,previous);
        capture(net);save("termination_geometry",t,"termination",false,rows);prev_time=t;
    }
    void finish(){
        if(!enabled)return;
        if(endpoint_only && !tracer)save("endpoint",prev_time,"endpoint",ok,rows);
        if(!tracer && !ok)save("last_state",prev_time,"last_state",false,rows);
        if(tracer){
            arrivals.close();paths.close();arrival_records.close();
            if(production){
                std::ofstream states(root+"/particle_outcomes.u8",std::ios::binary);
                states.write(reinterpret_cast<const char*>(particle_state.data()),particle_state.size());
                std::ofstream v(root+"/segment_visits.csv");v<<"segment_id,unique_particle_visits,visit_probability_per_injected\n"<<std::setprecision(17);
                for(size_t i=0;i<rows.size();i++)v<<i<<","<<segment_visits[i]<<","<<double(segment_visits[i])/n<<"\n";
                std::ofstream e(root+"/segment_transitions.csv");e<<"source,target,transition_events,conditional_probability_per_outgoing_event\n"<<std::setprecision(17);
                std::map<int,uint64_t> totals;for(auto kv:segment_transitions)totals[kv.first.first]+=kv.second;
                for(auto kv:segment_transitions)e<<kv.first.first<<","<<kv.first.second<<","<<kv.second<<","<<double(kv.second)/totals[kv.first.first]<<"\n";
            }
            uint64_t count[4]={0,0,0,0};double max_tau=0;
            for(int i=0;i<n;i++){count[particle_state[i]]++;max_tau=std::max(max_tau,max_times[i]);}
            std::ofstream m((root+"/tracer_metadata.csv").c_str());
            m<<"requested,injected,arrived,remaining,other_terminated,not_injected,reinjections,uniform_mass_per_particle,max_observed_tau_s,configured_horizon_s,normal_return\n"<<std::setprecision(17);
            m<<n<<","<<(n-count[0])<<","<<count[2]<<","<<count[1]<<","<<count[3]<<","<<count[0]<<","<<reinjections<<","<<1./n<<","<<max_tau<<","<<T<<","<<ok<<"\n";
            std::ofstream v((root+"/physical_visits.csv").c_str());v<<"physical_id,unique_particle_visits,visit_probability_per_injected\n"<<std::setprecision(17);
            for(int f=0;f<nphys;f++)v<<f<<","<<visits[f]<<","<<(n-count[0]>0?double(visits[f])/(n-count[0]):0)<<"\n";
            std::ofstream e((root+"/physical_transitions.csv").c_str());
            e<<"source,target,transition_events,conditional_probability_per_outgoing_event\n"<<std::setprecision(17);
            for(int a=0;a<nphys;a++){uint64_t total=0;for(int b=0;b<nphys;b++)total+=transitions[a*nphys+b];
                for(int b=0;b<nphys;b++)if(transitions[a*nphys+b])e<<a<<","<<b<<","<<transitions[a*nphys+b]<<","<<double(transitions[a*nphys+b])/total<<"\n";
            }
        }
        compact.close();
        if(production&&!tracer){
            uint64_t counts[4]={0,0,0,0};for(auto value:particle_state)counts[value]++;
            std::ofstream p(root+"/reaction_particle_accounting.csv");
            p<<"planned,first_injected,not_injected,arrived,not_arrived_or_removed,entrance_resets,first_representative_volume_m3,reset_representative_volume_m3\n"<<std::setprecision(17);
            p<<n<<","<<(n-counts[0])<<","<<counts[0]<<","<<counts[2]<<","<<counts[1]+counts[3]<<","<<reinjections<<","<<first_parcel_sum<<","<<reset_parcel_sum<<"\n";
        }
        std::ofstream s((root+"/termination.csv").c_str());s<<"last_time_s,normal_return,reason\n"<<std::setprecision(17)<<prev_time<<","<<ok<<","<<reason<<"\n";
        global.close();manifest.close();events.close();enabled=false;
    }
};
inline State& state(){static State s;return s;}
struct Guard {Guard(const NetworkMeshes& n,const Parameters& p){state().init(n,p);} ~Guard(){state().finish();}};
}
#endif
