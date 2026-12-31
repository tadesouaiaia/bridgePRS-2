#pragma once
#include "bridge_stats.hpp"
#include <memory>
#include <numeric>
#include <iomanip>
#include <set>

namespace plotting {
using std::string;
using std::vector;
using std::isfinite;
using bridge::check;
namespace fs=std::filesystem;
using Numbers=vector<double>;
using Labels=vector<string>;
inline bool starts(const string& s,const string& p){return s.compare(0,p.size(),p)==0;}
inline bool ends(const string& s,const string& p){return s.size()>=p.size()&&s.compare(s.size()-p.size(),p.size(),p)==0;}
inline string fixed(double x,int digits=2){
    if(!isfinite(x))return "-";
    std::ostringstream s;
    s.imbue(std::locale::classic());
    s<<std::fixed<<std::setprecision(digits)<<x;
    return s.str();
}
inline string countText(size_t n){
    string s=std::to_string(n);
    for(int i=int(s.size())-3;i>0;i-=3)s.insert(i,",");
    return s;
}
inline double value(const string& s){return s=="."?NAN:bridge::num(s);}
inline string label(const string& s){
    if(s=="sumstats")return "GWAS Sumstats";
    if(s=="jointstats")return "jointStats";
    if(s=="individual"||s=="indiv")return "Individual";
    if(s=="port")return "Direct";
    if(s=="none"||s.empty())return "-";
    return s;
}
struct Summary {
    double mean=0,sd=0,lo=0,hi=0;
    explicit Summary(const Numbers& v){
        if(v.empty())return;
        lo=hi=v[0];
        size_t n=0;
        for(double x:v){
            lo=std::min(lo,x); hi=std::max(hi,x);
            double dx=x-mean;
            mean+=dx/(++n); sd+=dx*(x-mean);
        }
        sd=std::sqrt(std::max(0.,sd/n));
    }
    string text()const{return fixed(mean)+", "+fixed(sd)+"\n"+fixed(lo)+", "+fixed(hi);}
};
struct Correlation {
    double mx=0,my=0,sxx=0,syy=0,sxy=0;
    size_t n=0;
    void add(double x,double y){
        double u=x-mx,v=y-my;
        mx+=u/(++n); my+=v/n;
        sxx+=u*(x-mx); syy+=v*(y-my); sxy+=u*(y-my);
    }
    double r()const{return sxx>0&&syy>0?std::clamp(sxy/std::sqrt(sxx*syy),-1.,1.):NAN;}
};
struct Effect {string a1,ref;double beta;};
using Effects=std::unordered_map<string,Effect>;
struct Point {double bp,logp;};
struct Study {
    string pop,n="-",r="-";
    fs::path model;
    std::map<int,vector<Point>> points;
    size_t count=0;
};
struct Estimate {string name; double val,lo=NAN,hi=NAN,prob=0;};
struct Score {
    string pop;
    Numbers x,y;
    double r=NAN,adjusted=NAN,auc=NAN;
};
struct Report {
    string target,trait="Phenotype",method="Sequential",baseTune,targetTune,similarity="-";
    bool binary=false,comparison=false;
    size_t weightCount=0;
    vector<Study> studies;
    vector<Estimate> estimates;
    vector<Score> scores;
    std::map<int,double> lengths;
    Study& study(const string& pop){
        check(!pop.empty()&&pop!="."&&pop!=".."&&pop.find_first_of("/\\:")==string::npos,"Invalid population in run log");
        for(auto& s:studies)if(s.pop==pop)return s;
        studies.emplace_back(); studies.back().pop=pop;
        return studies.back();
    }
};

// Stream chromosome tables. Do not accumulate the textual rows of a large GWAS.
template<class F> void records(const fs::path& path,F visit){
    std::unique_ptr<gzFile_s,decltype(&gzclose)> input(gzopen(path.string().c_str(),"rb"),gzclose);
    check(bool(input),"Cannot read "+path.string());
    char buf[32768]; string line;
    Labels header;
    auto process=[&]{
        auto row=bridge::fields(line);
        line.clear();
        if(row.empty())return;
        if(header.empty()){header=std::move(row);return;}
        check(row.size()>=header.size(),"Short row in "+path.string());
        visit(header,row);
    };
    while(gzgets(input.get(),buf,sizeof(buf))){
        line+=buf;
        if(!line.empty()&&line.back()=='\n')process();
    }
    int status;
    gzerror(input.get(),&status);
    check(status==Z_OK||status==Z_STREAM_END,"Read error in "+path.string());
    if(!line.empty())process();
    check(!header.empty(),"Empty input "+path.string());
}
inline int column(const Labels& head,const string& name){
    auto i=std::find(head.begin(),head.end(),name);
    check(i!=head.end(),"Missing report column "+name);
    return int(i-head.begin());
}
inline string token(const string& line,const string& key,const string& stop=" "){
    auto at=line.find(key);
    if(at==string::npos)return "";
    at+=key.size();
    auto end=stop.empty()?string::npos:line.find(stop,at);
    return line.substr(at,end-at);
}
inline void metadata(Report& report,const fs::path& root){
    fs::path cwd;
    string current;
    auto path=root/"logs/steps.log";
    if(!fs::is_regular_file(path))path=root/"logs/run.log";
    if(!fs::is_regular_file(path))return;
    std::ifstream stream(path);
    string line;
    while(std::getline(stream,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(starts(line,"WORKING_DIRECTORY="))cwd=token(line,"=", "");
        if(starts(line,"PHENOTYPE="))report.trait=token(line,"=","");
        if(starts(line,"PLAN ")){
            report.baseTune=label(token(line,"BASE_METHOD="));
            report.targetTune=label(token(line,"TARGET_METHOD="));
        }
        if(starts(line,"TARGET  POP=")&&report.target.empty())report.target=token(line,"POP=");
        if(starts(line,"TARGET=")||starts(line,"BASE=")){
            current=token(line,"=");
            report.study(current);
            if(starts(line,"TARGET="))report.target=current;
        }
        if(!current.empty()&&(starts(line,"N=")||starts(line,"TARGET=")||starts(line,"BASE="))){
            string n=token(line,"N=","");
            if(!n.empty()&&n.find_first_not_of("0123456789")==string::npos)
                report.study(current).n=countText(std::stoull(n));
        }
        if(starts(line,"SAVED_BASE=")||starts(line,"JOINT_BASE=")){
            const bool joint=starts(line,"JOINT");
            fs::path model=joint?token(line,"  INPUT=",""):token(line,"  MODEL=","  PHENOTYPE=");
            if(joint)model=model.parent_path();
            if(model.is_relative()&&!cwd.empty())model=cwd/model;
            report.study(token(line,"=")).model=model;
        }
    }
    if(fs::is_regular_file(root/"chromosome_correlations.tsv"))report.method="Joint";
    if(report.targetTune=="Direct")report.method="Direct port";
}
inline fs::path firstMatch(const fs::path& root,const string& folder,const string& suffix,bool quantify=false){
    vector<fs::path> found;
    for(auto& p:fs::directory_iterator(root)){
        if(!starts(p.path().filename().string(),folder)||!p.is_directory())continue;
        auto dir=quantify?p.path()/"quantify":p.path();
        if(!fs::is_directory(dir))continue;
        for(auto& e:fs::directory_iterator(dir)){
            auto name=e.path().filename().string();
            // scores.dat includes validation outcomes. all_scores.dat is the
            // unfiltered score file and must never shadow that exact name.
            bool matches=suffix.front()=='_'?ends(name,suffix):name==suffix;
            if(matches&&e.is_regular_file())found.push_back(e.path());
        }
    }
    return found.empty()?fs::path():*std::min_element(found.begin(),found.end());
}
inline fs::path predictions(const fs::path& root){
    auto f=firstMatch(root,"prs-combined_","_weighted_combined_preds.dat");
    if(!f.empty())return f;
    if(fs::is_regular_file(root/"validation/scores.dat"))return root/"validation/scores.dat";
    for(auto name:{"scores.dat","all_scores.dat"}){
        f=firstMatch(root,"prs-port_",name); if(!f.empty())return f;
    }
    for(auto name:{"prs-prior_","prs-single_"}){
        f=firstMatch(root,name,"_preds.dat",true); if(!f.empty())return f;
    }
    return {};
}
inline Score readScore(Report& report,const fs::path& root,const fs::path& path,
                       std::map<string,double>* sample=nullptr){
    Score s;
    Correlation cor;
    std::map<string,double> ids;
    int phen=-2;
    records(path,[&](const Labels& head,const Labels& row){
        if(phen==-2){
            auto it=std::find(head.begin(),head.end(),"pheno");
            phen=it==head.end()?-1:int(it-head.begin());
        }
        const double x=value(row.back()),y=phen<0?0:value(row[phen]);
        if(!isfinite(x)||!isfinite(y))return;
        s.x.push_back(x);
        if(phen>=0){
            s.y.push_back(y);cor.add(x,y);
            if(sample)check(ids.emplace(row[0],y).second,"Duplicate participant in direct port");
        }
    });
    if(sample){
        check(!ids.empty(),"No direct port validation outcomes");
        if(sample->empty())*sample=std::move(ids);
        else check(*sample==ids,"Direct ports have different validation samples");
    }
    s.r=cor.r();
    if(cor.n>2)s.adjusted=1-(1-s.r*s.r)*(cor.n-1.)/(cor.n-2.);
    if(fs::is_regular_file(root/"binary_evaluation.tsv")){
        bridge::Table t((root/"binary_evaluation.tsv").string());
        check(!t.rows.empty(),"Empty binary evaluation");
        report.binary=true;
        s.adjusted=value(t.rows[0].at(t.col("Nagelkerke_R2")));
        if(t.idx.count("AUC"))s.auc=value(t.rows[0].at(t.col("AUC")));
    }
    return s;
}
inline void readFinal(Report& report,const fs::path& root,Effects& effects){
    auto path=predictions(root);
    fs::path weights;
    if(!report.target.empty())weights=root/report.target/"snp_weights_weighted_model.dat";
    else weights=firstMatch(root,"","snp_weights_weighted_model.dat");
    if(!path.empty()){
        auto s=readScore(report,root,path);
        auto name=path.filename().string();
        if(ends(name,"_preds.dat")){
            if(report.target.empty())report.target=name.substr(0,name.find('_'));
            auto stem=path.string().substr(0,path.string().size()-10);
            weights=stem+"_snp_weights.dat";
            if(fs::is_regular_file(stem+"_var_explained.txt")){
                bridge::Table t(stem+"_var_explained.txt");
                for(auto& row:t.rows){
                    auto est=value(row[t.col("Est")]);
                    if(isfinite(est))report.estimates.push_back({row[0],est,value(row[t.col("2.5%")]),
                        value(row[t.col("97.5%")]),t.idx.count("Prob")?value(row[t.col("Prob")]):0});
                }
            }
            if(starts(path.parent_path().parent_path().filename().string(),"prs-single_"))report.method="Single population";
        }
        if(starts(path.parent_path().filename().string(),"prs-port_"))report.method="Direct port";
        if(report.estimates.empty()&&isfinite(s.adjusted))report.estimates.push_back({report.method,s.adjusted});
        report.scores.push_back(std::move(s));
    }
    if(!weights.empty()&&fs::is_regular_file(weights)){
        if(report.target.empty())report.target=weights.parent_path().filename().string();
        records(weights,[&](const Labels&,const Labels& row){
            check(row.size()>=4,"Expected SNP ID, alleles and weight");
            double beta=value(row.back());
            if(isfinite(beta))effects[row[0]]={row[1],row[2],beta};
        });
    }
    report.weightCount=effects.size();
}
inline void align(Correlation& c,const Effects& ref,const string& id,const Effect& e){
    auto it=ref.find(id);
    if(it==ref.end())return;
    const Effect& other=it->second;
    if(other.a1==e.a1&&other.ref==e.ref)c.add(other.beta,e.beta);
    else if(other.a1==e.ref&&other.ref==e.a1)c.add(other.beta,-e.beta);
}
inline void associations(Report& r,Study& s,const fs::path& dir,const Effects& weights,Effects& target){
    Correlation match,common;
    bool pair=!r.target.empty()&&r.studies.size()==2;
    auto read=[&](const fs::path& file,int chrom){
        int bp=-1,pv=-1,id=-1,coef=-1,a1=-1,a0=-1;
        records(file,[&](const Labels& header,const Labels& row){
            if(bp==-2)return;
            if(bp<0){
                // Earlier normalized GWAS files sometimes have no physical positions.
                if(chrom&&std::find(header.begin(),header.end(),"POS")==header.end()){bp=-2;return;}
                bp=column(header,chrom?"POS":"BP"); id=column(header,chrom?"ID":"SNP");
                pv=column(header,"P"); coef=column(header,"BETA");
                a1=column(header,"A1"); a0=column(header,"REF");
            }
            if(row[bp].empty()||row[bp].find_first_not_of("0123456789")!=string::npos)return;
            if(!chrom&&row[0].find_first_not_of("0123456789")!=string::npos)return;
            int k=chrom?chrom:std::stoi(row[0]);
            if(k<1||k>22)return;
            double pos=value(row[bp]),p=value(row[pv]);
            if(!isfinite(pos)||!(p>=0&&p<=1))return;
            s.points[k].push_back({pos,-std::log10(std::max(p,1e-300))});
            ++s.count;
            r.lengths[k]=std::max({r.lengths[k],pos,1.});
            if(!weights.empty()&&!weights.count(row[id]))return;
            Effect e{row[a1],row[a0],value(row[coef])};
            if(!isfinite(e.beta))return;
            align(match,weights,row[id],e);
            if(pair){
                if(s.pop==r.target)target[row[id]]=std::move(e);
                else align(common,target,row[id],e);
            }
        });
    };
    auto path=dir/"plot_data"/(s.pop+".gwas.gz");
    if(fs::is_regular_file(path))read(path,0);
    else for(int k=1;k<=22;++k){
        path=dir/"inputs"/s.pop/("chr"+std::to_string(k)+".tsv.gz");
        if(fs::is_regular_file(path))read(path,k);
    }
    s.r=fixed(match.r());
    if(isfinite(common.r()))r.similarity=fixed(common.r());
}
inline Report load(const fs::path& root,bool comparisonOnly,bool finishingTutorial){
    check(fs::is_directory(root),"Expected a BridgePRS result folder");
    Report r;
    Effects weights,ref;
    auto comp=root/"comparison.tsv";
    fs::path log=root/"logs/run.log";
    // The live tutorial renders before the pipeline commits its final status.
    if(!finishingTutorial&&fs::is_regular_file(log)){
        auto list=bridge::lines(log.string());
        // Older releases wrote the final timestamp after the status.
        if(!list.empty()&&starts(list.back(),"END_UNIX="))list.pop_back();
        check(!list.empty()&&list.back()=="STATUS=SUCCESS","Incomplete run. Check "+log.string());
    }
    if(comparisonOnly||fs::is_regular_file(comp)){
        bridge::Table t(comp.string());
        vector<Labels> evaluated;
        bool direct=true;
        std::set<string> tuning;
        for(auto& row:t.rows)if(row[t.col("status")]=="evaluated"){
            evaluated.push_back(row);
            direct=direct&&row[t.col("target_method")]=="port"&&row[t.col("folder")].find("_target-port-")!=string::npos;
            tuning.insert(row[t.col("base_method")]);
        }
        check(!evaluated.empty(),"No evaluated scores in comparison.tsv");
        if(direct&&tuning.size()==1){
            std::map<string,double> sample;
            std::set<string> bases;
            for(auto& row:evaluated){
                fs::path name=row[t.col("folder")];
                check(name==name.filename()&&name!="..","Invalid direct port path");
                auto dir=root/name;
                Report sub;metadata(sub,dir);
                if(r.target.empty())r.target=sub.target;
                check(r.target==sub.target&&sub.studies.size()==2,"Expected one direct port per base for this target");
                metadata(r,dir);
                auto result=predictions(dir);
                check(!result.empty(),"No direct scores in "+dir.string());
                bool binary=fs::is_regular_file(dir/"binary_evaluation.tsv");
                check(r.scores.empty()||r.binary==binary,"Mixed outcome types in direct ports");
                auto score=readScore(r,dir,result,&sample);
                for(auto& s:sub.studies)if(s.pop!=sub.target)score.pop=s.pop;
                check(bases.insert(score.pop).second,"Duplicate direct port");
                if(isfinite(score.adjusted))r.estimates.push_back({score.pop,score.adjusted});
                r.scores.push_back(std::move(score));
            }
            r.method="Direct port";
        }else{
            r.comparison=true;r.binary=t.idx.count("AUC");
            int metric=t.col(r.binary?"AUC":"linear_adjusted_R2");
            for(auto& row:evaluated){
                auto name=label(row[t.col("base_method")])+" / "+label(row[t.col("target_method")]);
                auto base=token(row[t.col("folder")],"_target-port-");
                if(!base.empty())name+=" ("+base+")";
                if(isfinite(value(row[metric])))r.estimates.push_back({name,value(row[metric])});
            }
            check(!r.estimates.empty(),"No finite performance estimates in comparison.tsv");
            return r;
        }
    }else{
        metadata(r,root);
        readFinal(r,root,weights);
        if(fs::is_directory(root/"plot_data"))for(const auto& e:fs::directory_iterator(root/"plot_data")){
            string file=e.path().filename().string();
            if(ends(file,".gwas.gz"))r.study(file.substr(0,file.size()-8));
        }
    }
    if(!r.target.empty()){
        r.study(r.target);
        const auto it=std::find_if(r.studies.begin(),r.studies.end(),[&](const Study& s){return s.pop==r.target;});
        std::rotate(r.studies.begin(),it,it+1);
    }
    for(auto& s:r.studies){
        if(r.method=="Direct port"&&s.pop==r.target)continue;
        associations(r,s,root,weights,ref);
        if(!s.count&&!s.model.empty())associations(r,s,s.model,weights,ref);
        if(!s.count&&!s.model.empty()){
            // Tutorial trees can be copied or moved after the model is saved.
            auto base=root.parent_path()/"base";
            if(fs::is_regular_file(base/"base-model.config"))associations(r,s,base,weights,ref);
        }
    }
    check(!r.studies.empty()&&(!r.lengths.empty()||!r.scores.empty()||r.weightCount),
          "No GWAS, scores or fitted weights found in "+root.string());
    if(r.target.empty())r.method="Base model";
    return r;
}
}
