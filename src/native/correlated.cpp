#include "chromosome_chain.hpp"
#include <atomic>
#include <memory>
#include <mutex>
#include <thread>

namespace bridge {
namespace {
using Eigen::VectorXd;
struct Reference {
    JointStudy study;
    vector<string> ids;
    std::unordered_set<string> keep;
    explicit Reference(const JointStudy& s):study(s){
        for(auto& r:Table(s.donors,false).rows)ids.push_back(r.at(1));
        for(auto& r:Table(s.qc,false).rows)keep.insert(r.at(0));
        check(std::isfinite(s.n)&&s.n>0,"Invalid discovery size for "+s.name);
    }
};
struct Marker {
    string id,a1,a0;
    int64_t bp;
    double scale;
};
struct Panel {
    Bed bed;
    Table summary;
    vector<size_t> selected;
    vector<int64_t> positions;
    std::unordered_map<string,size_t> index;
    int id,effect,other,beta,se;
    Panel(const Reference& ref,const string& chr):
        bed(ref.study.ld+chr),summary(ref.study.gwas+chr+ref.study.suffix),
        selected(bed.ids(ref.ids)){
        check(selected.size()>=10,"Fewer than ten LD donors for "+ref.study.name);
        id=summary.col("ID");effect=summary.col("A1");other=summary.col("REF");
        beta=summary.col("BETA");se=summary.col("SE");
        for(auto& row:Table(ref.study.ld+chr+".bim",false).rows){
            double bp=num(row.at(3));
            check(bp>=0 && bp<1e12 && bp==std::floor(bp),"Invalid reference coordinate");
            positions.push_back(int64_t(bp));
        }
        check(bed.vi.size()==bed.variants.size(),"Duplicate marker in joint LD panel");
        for(size_t i=0;i<summary.rows.size();i++){
            const auto& r=summary.rows[i];
            if(!ref.keep.count(r[id]) || !bed.vi.count(r[id]))continue;
            check(index.emplace(r[id],i).second,"Duplicate joint GWAS SNP "+r[id]);
        }
    }
    vector<Marker> candidates()const{
        vector<Marker> result;
        for(const auto& h:index){
            auto& row=summary.rows[h.second];
            Marker m{h.first,upper(row[effect]),upper(row[other]),positions[bed.vi.at(h.first)],0};
            if(m.bp>0 && unambiguous(m.a1,m.a0))result.push_back(std::move(m));
        }
        std::sort(result.begin(),result.end(),[](const Marker& a,const Marker& b){
            return a.bp==b.bp?a.id<b.id:a.bp<b.bp;
        });
        return result;
    }
    // Orient both the marginal Z and the standardized LD vector to the target.
    bool get(const Marker& site,VectorXd& x,double& z,double& h)const{
        auto it=index.find(site.id);
        if(it==index.end())return false;
        size_t i=bed.vi.at(site.id);
        if(positions[i]!=site.bp)return false;
        auto& row=summary.rows[it->second];
        auto& v=bed.variants[i];
        int sign=allele_switch(upper(row[effect]),upper(row[other]),site.a1,site.a0,true);
        int direction=allele_switch(upper(v.a1),upper(v.a0),site.a1,site.a0,true);
        if(!sign || !direction)return false;
        double error=num(row[se]);
        z=sign*num(row[beta])/error;
        check(error>0 && std::isfinite(error) && std::isfinite(z),"Invalid SE or effect for "+site.id);
        x.resize(selected.size());
        for(size_t j=0;j<selected.size();j++){
            double g=bed.dose(i,selected[j]);
            if(!std::isfinite(g))return false;
            x[j]=direction==1?g:2-g;
        }
        double f=x.mean()*.5;
        if(f<=.005 || f>=.995)return false;
        x.array()-=2*f;
        double norm=x.norm();
        if(norm==0)return false;
        x/=norm;
        h=2*f*(1-f);
        return true;
    }
};

struct Chromosome {
    vector<Marker> sites;
    vector<chain::Region> blocks;
    size_t targetRows=0;
    int cuts=0;
    Chromosome(const vector<Reference>& studies,int chr){
        const int k=studies.size();
        vector<Panel> panels;
        panels.reserve(k);
        for(auto& s:studies)panels.emplace_back(s,std::to_string(chr));
        targetRows=panels.front().summary.rows.size();
        vector<vector<VectorXd>> geno(k);
        vector<VectorXd> observations;
        auto finish=[&](){
            int m=observations.size();
            if(!m)return;
            chain::Region b;
            b.z.resize(m,k);
            for(int i=0;i<m;i++)b.z.row(i)=observations[i].transpose();
            for(int p=0;p<k;p++){
                Eigen::MatrixXd X(geno[p][0].size(),m);
                for(int i=0;i<m;i++)X.col(i)=geno[p][i];
                b.ld.emplace_back(X.transpose()*X);
                b.ld.back().diagonal().setOnes();
                geno[p].clear();
            }
            blocks.push_back(std::move(b));
            observations.clear();
        };
        for(auto& m:panels.front().candidates()){
            VectorXd z(k);
            vector<VectorXd> x(k);
            bool valid=true;
            for(int p=0;p<k;p++){
                double h=0;
                if(!panels[p].get(m,x[p],z[p],h)){valid=false;break;}
                if(p==0)m.scale=std::sqrt(h*studies[0].study.n);
            }
            if(!valid)continue;
            if(!sites.empty() && m.bp/1000000!=sites.back().bp/1000000)finish();
            if(observations.size()==1000){finish();cuts++;}
            for(int p=0;p<k;p++)geno[p].push_back(std::move(x[p]));
            observations.push_back(std::move(z));
            sites.push_back(std::move(m));
        }
        finish();
        check(!sites.empty(),string(k==1?"No usable target SNPs":"No usable shared SNPs")+" in chromosome "+std::to_string(chr)+
              ". Check alleles, QC lists, build and reference genotypes");
    }
};
struct ChromResult {
    vector<Marker> sites;
    vector<double> weights;
    string summary;
};

ChromResult fit_one(const vector<Reference>& ref,const ChainOptions& opt,int chr){
    Chromosome data(ref,chr);
    chain::Draws draws=chain::sample(data.blocks,opt,chr);
    ChromResult result;
    result.sites=std::move(data.sites);
    for(auto& b:draws.mean)for(int j=0;j<b.size();j++){
        double effect=b[j]/result.sites.at(result.weights.size()).scale;
        check(std::isfinite(effect),"Invalid target score weight");
        result.weights.push_back(effect);
    }
    std::ostringstream info;
    if(ref.size()==1){
        info<<chr<<'\t'<<ref.front().study.name<<"\tNA\t"
            <<data.targetRows<<'\t'<<result.sites.size()<<'\t'<<data.blocks.size()<<'\t'
            <<data.cuts<<'\t'<<draws.retained<<'\t'<<fmt(draws.global)
            <<"\tNA\tNA\tNA\tNA\n";
    }
    for(size_t i=0;i<ref.size();i++)for(size_t j=i+1;j<ref.size();j++){
        info<<chr<<'\t'<<ref[i].study.name<<'\t'<<ref[j].study.name<<'\t'
            <<data.targetRows<<'\t'<<result.sites.size()<<'\t'<<data.blocks.size()<<'\t'
            <<data.cuts<<'\t'<<draws.retained<<'\t'<<fmt(draws.global)<<'\t'
            <<fmt(draws.corr(i,j))<<'\t'<<fmt(draws.sd(i,j))<<'\t'
            <<fmt(draws.first(i,j))<<'\t'<<fmt(draws.last(i,j))<<'\n';
    }
    result.summary=info.str();
    return result;
}
}

void fit_correlated(const vector<JointStudy>& studies,const ChainOptions& opt,const string& root){
    check(!studies.empty() && studies.size()<=4,"Continuous shrinkage requires one to four studies");
    vector<Reference> ref;
    for(auto& s:studies)ref.emplace_back(s);
    const auto active=chromosomes();
    check(!active.empty() && opt.workers>=1,"No active chromosomes or workers");
    vector<ChromResult> results(active.size());
    std::atomic<size_t> cursor{0};
    std::exception_ptr failure;
    std::mutex guard;
    auto run=[&](){
        try{
            while(true){
                size_t i=cursor.fetch_add(1);
                if(i>=active.size())return;
                results[i]=fit_one(ref,opt,active[i]);
            }
        }catch(...){
            std::lock_guard<std::mutex> lock(guard);
            if(!failure)failure=std::current_exception();
            cursor.store(active.size());
        }
    };
    vector<std::thread> threads;
    try{
        for(int i=1;i<std::min(int(active.size()),opt.workers);i++)threads.emplace_back(run);
    }catch(...){
        cursor.store(active.size());
        for(auto& t:threads)t.join();
        throw;
    }
    run();
    for(auto& t:threads)t.join();
    if(failure)std::rethrow_exception(failure);
    std::unordered_set<string> ids;
    for(auto& r:results)for(auto& s:r.sites)
        check(ids.insert(s.id).second,"SNP ID appears on more than one chromosome: "+s.id);
    std::ofstream diag(root+"/chromosome_correlations.tsv");
    diag<<"chr\tpop1\tpop2\ttarget_rows\tmarkers\tblocks\tdensity_cuts\tdraws\tmean_phi\tmean_rho\tsd_rho\tfirst_half\tsecond_half\n";
    fs::create_directories(root+"/"+studies.front().name);
    std::ofstream data(root+"/"+studies.front().name+"/snp_weights_weighted_model.dat");
    data<<"SNP.id ALLELE1 ALLELE0 beta3\n";
    for(auto& r:results){
        diag<<r.summary;
        for(size_t i=0;i<r.sites.size();i++){
            auto& m=r.sites[i];
            data<<m.id<<' '<<m.a1<<' '<<m.a0<<' '<<fmt(r.weights.at(i))<<'\n';
        }
    }
    data.close();diag.close();
    check(data && diag,"Failed to save correlated model");
}
}
