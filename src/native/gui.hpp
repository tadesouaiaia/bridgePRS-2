#pragma once

// Shared by the native dialogs. Building a plan is read-only until the user
// confirms the exact command. No shell runs any user-provided text.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include "ld_labels.hpp"
#include "gui_run.hpp"
#include "gui_result.hpp"
#include "gui_banner.hpp"
#include "run_folder.hpp"

namespace gui {
namespace fs=std::filesystem;
using std::string;
using Strings=std::vector<string>;
enum Action { Cancel, Next, Back, Extra, Refresh, RemoveBase };
enum Kind { Edit, File, Folder, Choice, Preview, Workflows, Locked, GwasFile, Layout, Column, FileStatus, SampleSize, BedFile, Check, DisabledCheck, ConfigPath, LDChoice };
struct Field {
    string name;
    string& value;
    Kind kind=Edit;
    Strings options={};
    string tooltip="";
};
struct Page {
    string title,tip;
    std::vector<Field> fields;
    string next="Next", extra="", error="";
    bool back=true;
    std::function<string(const Strings&)> commandPreview;
    string removeBase;
    RunOutput* progress=nullptr;
    Result* result=nullptr;
};
using Dialog=std::function<Action(Page&)>;
inline void require(bool ok,const string& msg) {
    if (!ok) throw std::runtime_error(msg);
}
inline string clean(string s) {
    require(s.find_first_of("\r\n\0",0,3)==string::npos,"Use one line per field.");
    auto start=s.find_first_not_of(" \t");
    return start==string::npos?"":s.substr(start,s.find_last_not_of(" \t")-start+1);
}
inline bool label(const string& s) {
    return !s.empty() && s.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==string::npos;
}
inline string number(const string& s,string name) {
    require(!s.empty() && s.size()<=10 && s.find_first_not_of("0123456789")==string::npos &&
            std::stoll(s)>0 && std::stoll(s)<=2147483647LL,"Enter a positive whole number for "+name+".");
    return std::to_string(std::stoll(s));
}
inline string path(const string& name,const string& value,bool directory=false) {
    require(!value.empty(),"Choose "+name+".");
    auto p=fs::absolute(value).lexically_normal();
    require(directory?fs::is_directory(p):fs::is_regular_file(p),"Cannot find "+name+" at "+p.string());
    return p.string();
}
inline std::pair<string,string> series(const string& file,bool bed) {
    // Recognize chr7 or a single unambiguous chromosome token. Never use a
    // number from a parent directory, sample size or file extension as a guess.
    auto p=fs::path(file);
    string name=p.filename().string();
    std::vector<std::pair<string,string>> hits,explicitChr;
    for(size_t i=0;i<name.size();) {
        if(!std::isdigit((unsigned char)name[i])) {++i;continue;}
        size_t j=i;
        while(i<name.size() && std::isdigit((unsigned char)name[i])) ++i;
        if(i-j>2 || name[j]=='0' || std::stoi(name.substr(j,i-j))>22) continue;
        auto prefix=(p.parent_path()/name.substr(0,j)).string(),suffix=name.substr(i);
        if(bed && suffix!=".bed") continue;
        string tag=j>=3?name.substr(j-3,3):"";
        for(auto& c:tag)c=char(std::tolower((unsigned char)c));
        if(tag=="chr"||bed)explicitChr.emplace_back(prefix,suffix);
        for(int chr=1;chr<=22;++chr) {
            auto other=prefix+std::to_string(chr)+suffix;
            if(other!=file && fs::is_regular_file(other)){hits.emplace_back(prefix,suffix);break;}
        }
    }
    if(!explicitChr.empty())hits=explicitChr;
    require(hits.size()==1,bed?"Choose a chromosome PLINK file such as chr1.bed.":
           "Select a file such as chr1.tsv.gz or choose one genome-wide file.");
    if(bed)for(string ext:{".bim",".fam"}) {
        auto other=p;other.replace_extension(ext);
        require(fs::is_regular_file(other),"Missing PLINK companion "+other.string());
    }
    return hits.front();
}
inline string quote(const string& s) {
    if(!s.empty()&&s.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_./-")==string::npos)return s;
    string r="'";
    for(char c:s) {
#ifdef _WIN32
        r+=c=='\''?"''":string(1,c);
#else
        r+=c=='\''?"'\\''":string(1,c);
#endif
    }
    return r+"'";
}
const string noGenotypes="None",genomeSet="One genome-wide set";
struct Study {
    string pop,n,ld,ldpop,snps,gwas,layout="Per chromosome",bed,tune,valid;
    string bedLayout=noGenotypes,bedStatus,demoPath,automaticN;
    string saveAs,defaultPath;
    bool usesGenotypes()const{return bedLayout!=noGenotypes;}
    bool hasValidation()const{return usesGenotypes()&&!valid.empty();}
    string scale="Detect from header",cases,controls,inspected,fileStatus,problem;
    Strings header;
    std::map<string,string> inferred;
    std::set<string> ambiguous;
    bool demo=false;
    std::map<string,string> columns;
};
void generateSNPs(Study study,const fs::path& file);
void prepareBed(const Study&,const fs::path&);
struct Plan {
    std::vector<Study> splitBeds;
    std::vector<std::pair<Study,fs::path>> generate;
    fs::path folder;
    std::vector<std::pair<fs::path,string>> configs;
    Strings args;
    string executable;
    string command() const {
#ifdef _WIN32
        string result="& ";
        const string continuation=" `\n";
#else
        string result;
        const string continuation=" \\\n";
#endif
        result+=quote(executable);
        // Wrap at argument boundaries only. Leave the continuation character
        // immediately before the newline, including when a path needs quoting.
        for(size_t i=0;i<args.size();++i) {
            if(args[i].rfind("--",0)==0)result+=continuation+"  ";
            else if(i>=3 && i<3+configs.size())result+=continuation+"    ";
            else result+=" ";
            result+=quote(args[i]);
        }
        return result;
    }
    // Keep the preview, command.txt and the argv passed to the pipeline identical.
    void setPaths(const Strings& names) {
        require(names.size()==configs.size(),"Missing config paths.");
        for(size_t j=0;j<names.size();++j) {
            auto name=clean(names[j]);
            require(!name.empty(),"Enter a path for every config file.");
            fs::path file(name);
            require(file.has_filename()&&file.filename()!="."&&file.filename()!="..","Choose a config file name.");
            if(file.is_relative())file=folder/file;
            configs[j].first=file.lexically_normal();
            args.at(3+j)=configs[j].first.string(); // pipeline, stage, --config_files, ...
        }
    }
    string preview(const Strings& names)const {
        try {
            Plan copy=*this;
            copy.setPaths(names);
            return copy.command();
        } catch(const std::exception& e) {return e.what();}
    }
    void save() const {
        // Check the entire list before creating a run or writing any user-selected file.
        std::set<fs::path> destinations;
        auto reserve=[&](fs::path file){
            file=fs::weakly_canonical(file);
#ifdef _WIN32
            auto text=file.string();
            for(auto& c:text)c=char(std::tolower((unsigned char)c));
            file=text;
#endif
            require(destinations.insert(file).second,"Choose a distinct config path for each study. Duplicate path: "+file.string());
        };
        reserve(folder/"command.txt");
        reserve(folder/".bridgeprs-run");
        reserve(folder/"BridgePRS-2_run.pdf");
        for(auto& item:generate)reserve(item.second);
        for(const auto& item:configs) {
            const auto& file=item.first;
            reserve(file);
            require(!fs::exists(fs::symlink_status(file)),"File already exists. Choose a new config path: "+file.string());
            auto relative=file.lexically_relative(folder);
            if(!relative.empty())require(*relative.begin()!="results"&&*relative.begin()!="genotypes"&&*relative.begin()!="configs",
                                        "Choose a config file outside the run's working subfolders.");
        }
        for(const auto& item:configs) {
            auto parent=item.first.parent_path();
            while(!parent.empty()&&parent!=parent.root_path()) {
                require(!destinations.count(fs::weakly_canonical(parent)),"A config path is also used as a folder.");
                if(fs::exists(parent)){require(fs::is_directory(parent),"Not a folder: "+parent.string());break;}
                parent=parent.parent_path();
            }
        }
        require(run_folder::reserve(folder),"Run folder already exists. Choose a new name.");
        if(!generate.empty())fs::create_directory(folder/"configs");
        auto write=[](const fs::path& file,const string& contents) {
            fs::create_directories(file.parent_path());
            auto out=std::fopen(file.string().c_str(),"wbx");
            require(out!=nullptr,"Cannot create "+file.string()+". Check the folder and choose a new file name.");
            auto n=std::fwrite(contents.data(),1,contents.size(),out);
            require(std::fclose(out)==0&&n==contents.size(),"Cannot write "+file.string());
        };
        for(auto& s:splitBeds)prepareBed(s,folder/"genotypes"/s.pop);
        for(auto& item:generate)generateSNPs(item.first,item.second);
        for(auto& c:configs)write(c.first,c.second);
        write(folder/"command.txt",command()+"\n");
    }
};
const string full="Full Cross-Ancestry Pipeline",reuse="Cross-Ancestry w/Existing Base Model",
             base="Build Reusable Base",single="Single Ancestry Run";
const Strings workflows{full,reuse,base,single};
const std::map<string,string> workflowInputs{
    {full,"1 Target, 1 or More Bases"},
    {reuse,"1 Target, 1 Saved Base Configuration"},
    {base,"1 or More Bases"},
    {single,"1 Target"}
};
const string automatic="Automatic",indiv="Individual-level",summary="Summary statistics";
const string rr="Bayesian ridge regression (RR)",cs="Continuous shrinkage (CS)";
const string fit="Estimate target effects",port="Direct port";
inline string method(const string& m) {
    require(m==automatic||m==indiv||m==summary,"Choose Automatic, Individual-level or Summary statistics.");
    return m==automatic?"auto":m==indiv?"indiv":"sumstats";
}
struct ModelInfo {
    Strings names;
    std::map<string,string> originalLD,ld;
    bool rrIndiv=true,rrSummary=true,cs=true,port=true;
};
inline string nextOutput(const fs::path& parent) {
    return run_folder::nextName(parent);
}
struct Setup {
    string workflow=full,baseMethod=automatic,targetMethod=automatic,model,portable="No";
    string operation=fit,estimator=rr,cross="No";
    ModelInfo saved;
    int count=1; // Required first base plus accepted additions. Drafts are excluded.
    bool savedOutcome=false;
    string parent=fs::absolute(run_folder::parent()).string(),name=nextOutput(parent),cores="2",trait="y",outcome="Quantitative";
    std::array<Study,4> study; // target first, then up to three bases
    bool hasBase()const{return workflow==full||workflow==base;}
    int first()const{return workflow==base?1:0;}
    int last()const{return hasBase()?count:0;}
    bool gwas(int i)const{return i!=0||operation!=port;}
    bool canTune(int i)const {
        const auto& s=study.at(i);
        return s.usesGenotypes()&&!s.bed.empty()&&!s.tune.empty();
    }
    bool individual(int i)const {
        if(!i && (!gwas(i)||estimator==cs))return false;
        const auto& m=i?baseMethod:targetMethod;
        return m==indiv||(m==automatic&&canTune(i)&&(i||workflow!=reuse||saved.rrIndiv));
    }
    bool usesPhenotypes()const {
        for(int i=first();i<=last();++i)
            if(individual(i)||(!i&&study[i].hasValidation()))return true;
        return false;
    }
    void checkTrait()const {
        require(!trait.empty() && trait[0]!='-' && trait.find_first_of("\t ")==string::npos,"Enter the phenotype column name.");
    }
    fs::path destination() const {
        require(!name.empty() && name!="." && name!=".." &&
                name.find_first_of("/\\:*?\"<>|")==string::npos && name.back()!='.',
                "Enter a new folder name without path separators.");
        auto dir=fs::absolute(parent).lexically_normal();
        if(dir!=fs::absolute(run_folder::parent())||fs::exists(dir))path("the output parent folder",parent,true);
        auto dest=dir/name;
        require(!fs::exists(fs::symlink_status(dest)),"Choose a new run name. "+dest.string()+" already exists.");
        return dest;
    }
    string config(int i)const {
        auto& s=study.at(i);
        require(label(s.pop),"Enter a population name using letters, digits, _ or -.");
        std::ostringstream f;
        auto put=[&](string k,string v){f<<k<<"="<<clean(v)<<"\n";};
        put("POP",s.pop);
        if(gwas(i)) {
            string ldpop=s.ldpop.empty()?s.pop:s.ldpop;
            require(label(ldpop),"Check the LD population label.");
            auto ld=path("the LD reference folder",s.ld,true);
            path("the population ID list",(fs::path(ld)/(ldpop+"_IDs.txt")).string());
            put("LDPOP",ldpop);put("LD_PATH",ld);
            put("SNP_FILE",s.snps.empty()?(destination()/"configs"/(s.pop+".snps.txt")).string():path("the SNP list",s.snps));
            auto file=path("the GWAS summary file",s.gwas);
            if(s.layout=="Per chromosome") {
                auto q=series(file,false);
                put("SUMSTATS_PREFIX",q.first);put("SUMSTATS_SUFFIX",q.second);
            }else put("SUMSTATS_FILE",file);
            put("SUMSTATS_SIZE",number(s.n,"GWAS sample size"));
            if(outcome=="Binary (0/1)") {
                if(s.scale!="Detect from header")put("EFFECT_TYPE",s.scale);
                if(!s.cases.empty()||!s.controls.empty()) {
                    auto a=number(s.cases,"cases"),b=number(s.controls,"controls");
                    require(std::stoll(a)+std::stoll(b)==std::stoll(s.n),"Cases and controls must sum to the GWAS sample size.");
                    put("N_CASES",a);put("N_CONTROLS",b);
                }
            }
            // Keep automatic REF handling for PLINK rows where A1 is the reference allele.
            for(auto& kv:s.columns)if(!kv.second.empty() &&
                 !(kv.first=="REF" && s.inferred.count("REF") && s.inferred.at("REF")==kv.second))
                put("SSF-"+kv.first,kv.second);
        }
        bool validate=!i && s.hasValidation();
        require(gwas(i)||s.usesGenotypes(),"Direct port requires target genotypes.");
        require(!individual(i)||canTune(i),"Individual-level tuning requires genotypes and tuning phenotypes.");
        if(individual(i)||validate||!gwas(i)) {
            auto bed=path("a PLINK .bed file",s.bed);
            put("GENOTYPE_PREFIX",s.bedLayout==genomeSet?(destination()/"genotypes"/s.pop/"chr").string():series(bed,true).first);
        }
        if(individual(i))put("TUNING_PHENOTYPES",path("tuning phenotypes",s.tune));
        if(validate) {
            put("VALIDATION_PHENOTYPES",path("validation phenotypes",s.valid));
            require(!individual(i)||!fs::equivalent(s.tune,s.valid),"Use separate tuning and validation samples.");
        }
        return f.str();
    }
    Plan build(const string& exe)const {
        Plan plan;plan.folder=destination();
        auto& a=plan.args;
        a={"pipeline",workflow==full?"go":workflow==base?"base":"target","--config_files"};
        std::set<string> names;
        for(int i=first();i<=last();++i) {
            auto text=config(i);
            if(study[i].bedLayout==genomeSet && (individual(i)||(!i&&!study[i].valid.empty())||!gwas(i)))
                plan.splitBeds.push_back(study[i]);
            if(gwas(i)&&study[i].snps.empty())plan.generate.emplace_back(study[i],plan.folder/"configs"/(study[i].pop+".snps.txt"));
            string pop=study[i].pop;
            for(char& c:pop)c=char(std::tolower((unsigned char)c));
            require(names.insert(pop).second,"Choose different labels for the target and each base.");
            auto file=plan.folder/(pop+".config");
            plan.configs.emplace_back(file,text);a.push_back(file.string());
        }
        auto option=[&](string key,string value){a.push_back(key);a.push_back(value);};
        if(workflow==reuse)option("--model",path("base-model.config",model));
        if(hasBase())option(workflow==base?"--tuneData":"--baseTuneData",method(baseMethod));
        if(workflow==base&&portable=="Yes"){
            for(int i=1;i<=count;++i)require(!individual(i),"Separate portable tuning requires summary statistics for all bases.");
            a.push_back("--prepare-port");
        }
        if(workflow!=base) {
            if(workflow==reuse)for(auto& pop:saved.names)require(pop!=study[0].pop,"A saved base already has the target population name.");
            if(operation==port) {
                require(workflow!=single && (workflow!=reuse||saved.port),"Direct port requires a base model with portable SNP weights.");
                a.push_back("--port");
            } else {
                require(estimator==rr||estimator==cs,"Select RR or CS.");
                require(estimator!=cs||targetMethod!=indiv,"Individual-level CS tuning is unavailable.");
                if(workflow==reuse)require(estimator==cs?saved.cs:(individual(0)?saved.rrIndiv:saved.rrSummary),
                         "This saved base does not contain the required inputs for this analysis.");
                if(workflow==reuse && (estimator==cs||cross=="Yes")) {
                    for(const auto& item:saved.ld) {
                        const auto& pop=item.first;
                        const string folder=path("the saved LD folder for "+pop,item.second,true);
                        if(folder!=saved.originalLD.at(pop))option("--base-ld",pop+"="+folder);
                    }
                }
                option(workflow==full?"--targetTuneData":"--tuneData",method(targetMethod));
                option("--estimator",estimator==cs?"cs":"rr");
                if(cross=="Yes") {
                    require(workflow!=single,"Cross-population effect correlations require at least two GWAS.");
                    a.push_back("--crossCorrs");
                }
            }
        }
        if(usesPhenotypes()) {
            checkTrait();
            option("--phenotype",trait);
        }
        option("--binary",outcome=="Binary (0/1)"?"1":"0");
        option("--cores",number(cores,"CPU cores"));option("--out",(plan.folder/"results").string());
        plan.executable=fs::is_regular_file(exe)?fs::absolute(exe).lexically_normal().string():exe;
        return plan;
    }
};
} // namespace gui
