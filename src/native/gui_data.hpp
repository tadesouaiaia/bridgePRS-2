#pragma once
#include "bridge_stats.hpp"

namespace gui {
namespace reader {
using namespace std;
using bridge::check;
using bridge::fields;
using SS=Strings;
#include "gwas_header.hpp"
}
const string directLayout="No GWAS (direct port)";
const std::vector<std::pair<string,string>> requiredColumns{
    {"SNPID","Variant ID"},{"ALT","Effect allele"},{"REF","Other allele"},{"BETA","BETA/OR"},{"P","P value"}
};
inline void prefill(Setup& run,const string& exe="") {
    fs::path data="data";
    auto bundled=[](const fs::path& root){return fs::is_regular_file(root/"pop_AFR/sumstats/AFR.chr1.glm.linear.gz");};
    if(!bundled(data) && !exe.empty()){
        std::error_code ec;
        auto program=fs::canonical(exe,ec);
#ifdef __linux__
        if(ec)program=fs::canonical("/proc/self/exe",ec);
#endif
        if(!ec && bundled(program.parent_path()/"data"))data=program.parent_path()/"data";
    }
    for(auto& s:run.study)if(fs::is_directory(data/"1000G_sample"))s.ld=(data/"1000G_sample").string();
    auto fill=[&](int i,const string& pop,const string& n){
        auto& s=run.study[i];
        fs::path root=data/("pop_"+pop);
        auto file=root/"sumstats"/(pop+".chr1.glm.linear.gz");
        if(!fs::is_regular_file(file))return;
        s.demo=true;s.demoPath=data.string();s.pop=s.ldpop=pop;s.n=s.automaticN=n;
        s.bedLayout="Per chromosome";
        s.snps=(data/"qc_snplist.txt").string();
        s.gwas=file.string();s.bed=(root/"genotypes/chr1.bed").string();
        s.tune=(root/"phenotypes"/(pop+"_test.dat")).string();
        if(!i)s.valid=(root/"phenotypes"/(pop+"_valid.dat")).string();
    };
    fill(0,"AFR","20000");fill(1,"EUR","80000");fill(2,"EAS","20000");
}
inline string ranges(const std::vector<int>& numbers) {
    std::ostringstream a;
    for(size_t j=0;j<numbers.size();++j){
        if(j)a<<", ";
        int b=numbers[j];a<<b;
        while(j+1<numbers.size() && numbers[j+1]==numbers[j]+1)++j;
        if(b!=numbers[j])a<<"-"<<numbers[j];
    }
    return a.str();
}
inline void nonempty(const fs::path& file) {
    require(fs::is_regular_file(file)&&fs::file_size(file)>0,"Missing or empty file: "+file.string());
}
inline Strings filesFor(Study& s) {
    auto full=path("GWAS Summary Stats",s.gwas);
    if(s.layout!="Per chromosome"){s.fileStatus="1 genome-wide file";return {full};}
    auto [prefix,suffix]=series(full,false);
    Strings paths;
    std::vector<int> have,missing;
    for(int c=1;c<=22;++c) {
        auto file=prefix+std::to_string(c)+suffix;
        if(fs::is_regular_file(file)&&fs::file_size(file)>0){have.push_back(c);paths.push_back(file);}
        else missing.push_back(c);
    }
    s.fileStatus=missing.empty()?"Found 22 files (chr1-22) from "+fs::path(full).filename().string():
        "Found "+std::to_string(have.size())+" of 22 files. Missing chr "+ranges(missing);
    if(!missing.empty())s.problem="Missing or empty chromosome files: "+ranges(missing)+". Select a complete set or one genome-wide file.";
    return paths;
}
inline std::pair<Strings,char> headerOf(reader::InputLine& in) {
    string line;
    do{require(in.next(line),"Missing GWAS header in "+in.path);}while(reader::trim(line).empty()||line.rfind("##",0)==0);
    char sep=line.find('\t')!=string::npos?'\t':line.find(',')!=string::npos?',':line.find(';')!=string::npos?';':0;
    auto h=reader::tokens(line,sep);
    std::set<string> seen;
    for(auto& item:h)require(!item.empty()&&seen.insert(item).second,"Blank or repeated column in "+in.path+": "+item);
    require(!h.empty(),"Missing column names in "+in.path);
    return {h,sep};
}
inline void inferColumns(Study& s) {
    for(auto& [key,names]:reader::aliases) {
        Strings hits;
        for(auto& col:s.header)
            if(std::find(names.begin(),names.end(),reader::norm(col))!=names.end())hits.push_back(col);
        if(hits.empty() && key=="ALT")for(auto& col:s.header)if(reader::norm(col)=="ALT")hits.push_back(col);
        if(hits.size()==1)s.inferred[key]=hits.front();
        if(hits.size()>1)s.ambiguous.insert(key);
    }
    s.columns=s.inferred;
}
inline string signature(const Study& s){return s.layout+"\n"+s.gwas;}
inline void inspect(Study& s,bool verify=false) {
    if(s.layout==directLayout)return;
    bool changed=s.inspected!=signature(s);
    if(!changed&&!verify)return;
    auto previous=s.header;
    const string old=s.inspected.substr(s.inspected.find('\n')+1);
    bool newPath=!s.inspected.empty() && old!=s.gwas;
    if(newPath && !old.empty() && !s.gwas.empty()){
        auto a=fs::absolute(old).lexically_normal().string();
        auto b=fs::absolute(s.gwas).lexically_normal().string();
        try { newPath=a!=b && (s.layout!="Per chromosome" || series(a,false)!=series(b,false)); }
        catch(const std::exception&) {newPath=true;}
    }
    if(newPath) {
        if(s.demo) {
            const string root=(fs::path(s.demoPath)/"pop_").string();
            if(s.bed.rfind(root,0)==0){s.bed.clear();s.bedLayout=noGenotypes;}
            if(s.tune.rfind(root,0)==0)s.tune.clear();
            if(s.valid.rfind(root,0)==0)s.valid.clear();
            if(s.snps==(fs::path(s.demoPath)/"qc_snplist.txt").string())s.snps.clear();
            s.demo=false;
        }
        // The user can enter N before browsing. Only discard a previous automatic value.
        if(s.n==s.automaticN)s.n.clear();
        s.automaticN.clear();
        s.cases.clear();s.controls.clear();s.scale="Detect from header";
    }
    s.inspected=signature(s);
    s.fileStatus="Choose a GWAS file";s.problem.clear();
    if(changed){s.header.clear();s.inferred.clear();s.ambiguous.clear();s.columns.clear();}
    if(s.gwas.empty()){s.problem="Choose a GWAS summary statistics file.";return;}
    try {
        auto files=filesFor(s);
        string observed;
        size_t rows=0;
        bool uniform=s.n.empty();
        char sep=0;
        for(size_t j=0;j<files.size();j++) {
            reader::InputLine in(files[j]);
            auto [h,delimiter]=headerOf(in);
            if(j==0) {
                if(!changed)require(h==previous,"The GWAS header changed. Reselect the file.");
                s.header=h;sep=delimiter;
                if(changed)inferColumns(s);
            }else require(h==s.header && delimiter==sep,"Different GWAS header or separator in "+files[j]);
            // Infer N only if every data row was inspected and N was constant.
            // Large studies keep the editable sample-size field for manual entry.
            auto it=s.inferred.find("N");
            if(it==s.inferred.end())uniform=false;
            string line;bool found=false;
            while(in.next(line)) {
                if(reader::trim(line).empty())continue;
                found=true;
                auto fields=reader::tokens(line,sep);
                require(fields.size()==h.size(),"Wrong number of columns in "+files[j]);
                if(!uniform||++rows>50000){uniform=false;break;}
                auto x=fields.at(std::find(h.begin(),h.end(),it->second)-h.begin());
                if(observed.empty())observed=x;
                if(x!=observed||x.empty()){uniform=false;break;}
            }
            require(found,"No GWAS data in "+files[j]);
        }
        if(uniform && !observed.empty() && observed.find_first_not_of("0123456789")==string::npos && observed!="0")s.n=s.automaticN=observed;
    } catch(const std::exception& e) {s.problem=e.what();s.fileStatus="Check GWAS files";}
}
inline void plinkSet(const string& prefix) {
    for(int c=1;c<=22;++c)for(auto ext:{".bed",".bim",".fam"})
        nonempty(prefix+std::to_string(c)+ext);
}
#include "gui_genotypes.hpp"
inline void checkData(Study& s) {
    require(label(s.pop),"Enter a population label using letters, digits, _ or -.");
    if(s.layout!=directLayout) {
        inspect(s,true);require(s.problem.empty(),s.problem);
        std::set<string> used;
        for(auto& [key,name]:requiredColumns)require(!s.columns[key].empty(),"Choose a column for "+name+".");
        if(s.layout=="One genome-wide file")require(!s.columns["CHR"].empty(),"Select the chromosome column.");
        for(auto& key:s.ambiguous)require(!s.columns[key].empty(),"Choose one "+key+" field under Column names.");
        for(auto& [key,val]:s.columns)if(!val.empty()){
            require(std::find(s.header.begin(),s.header.end(),val)!=s.header.end(),"Column not found in the GWAS: "+val);
            require(used.insert(val).second,"Column used twice: "+val);
        }
        number(s.n,"GWAS sample size");
        auto dir=fs::path(path("the LD reference folder",s.ld,true));
        const auto labels=ld_panel::discover(dir);
        require(!labels.empty(),"Choose an LD reference folder containing nonempty population ID files such as AFR_IDs.txt.");
        require(std::find(labels.begin(),labels.end(),s.ldpop)!=labels.end(),
                "Choose an LD population from the selected folder. "+ld_panel::summary(labels)+".");
        auto ids=dir/(s.ldpop+"_IDs.txt");
        nonempty(ids);if(!s.snps.empty())nonempty(path("the SNP list",s.snps));
        plinkSet((dir/"chr").string());
        std::ifstream list(ids);string line;
        std::set<string> names;
        while(std::getline(list,line)) {
            auto f=bridge::fields(line);
            if(f.empty())continue;
            require(f.size()>=2 && names.insert(f[1]).second,"Expected two columns and unique IIDs in "+ids.string());
        }
        for(int c=1;c<=22;++c) {
            auto fam=dir/("chr"+std::to_string(c)+".fam");
            std::ifstream file(fam);bool match=false;
            while(std::getline(file,line)){
                auto f=bridge::fields(line);
                if(f.size()>=2&&names.count(f[1])){match=true;break;}
            }
            require(match,"No "+s.ldpop+" IDs found in "+fam.string());
        }
    }
    if(!s.usesGenotypes()) {
        require(s.layout!=directLayout,"Direct port requires target genotypes.");
        return;
    }
    if(!s.bed.empty()||s.layout==directLayout)
        inspectBed(s,true);
    if(!s.tune.empty()&&s.layout!=directLayout)nonempty(s.tune);
    if(!s.valid.empty())nonempty(s.valid);
}
// Inspect metadata for the options page. The pipeline still validates model
// version, data files and compatibility when it opens the chosen model.
inline std::map<string,string> modelFields(const fs::path& file) {
    std::ifstream in(file);
    require(bool(in),"Cannot open model file "+file.string());
    std::map<string,string> fields;
    string line;
    while(std::getline(in,line)) {
        auto at=line.find('=');
        if(at!=string::npos)fields[line.substr(0,at)]=reader::trim(line.substr(at+1));
    }
    return fields;
}
inline bool savedCsInputs(const fs::path& config,const std::map<string,string>& meta) {
    auto get=[&](const string& k){auto v=meta.find(k);return v==meta.end()?string():v->second;};
    auto mask=get(meta.count("MODEL_DISCOVERY_CHROMOSOMES")?"MODEL_DISCOVERY_CHROMOSOMES":"MODEL_CHROMOSOMES"),source=get("SOURCE");
    if(source.empty()||get("SUMSTATS_SUFFIX")!=".tsv.gz"||get("MODEL_LD").empty()||
       mask.size()!=22||mask.find('1')==string::npos)return false;
    // A missing normalized GWAS need not prevent use of the fitted RR priors.
    for(size_t j=0;j<mask.size();++j)if(mask[j]=='1') {
        auto file=config.parent_path()/(source+std::to_string(j+1)+".tsv.gz");
        if(!fs::is_regular_file(file))return false;
        try {
            reader::InputLine input(file.string());
            auto cols=headerOf(input).first;
            if(std::find(cols.begin(),cols.end(),"SE")==cols.end())return false;
        } catch (const std::exception&) {return false;}
    }
    return true;
}
inline void readModel(Setup& s) {
    fs::path file=path("base-model.config",s.model);
    auto index=modelFields(file);
    require(!index["BRIDGEPRS_BASE_MODEL"].empty() && std::set<string>{"1","2","3"}.count(index["BASE_COUNT"]),
            "Select the saved base-model.config index from pipeline base.");
    ModelInfo saved;
    string outcome;
    for(int i=1;i<=std::stoi(index["BASE_COUNT"]);++i) {
        string stem="BASE_"+std::to_string(i)+"_",pop=index[stem+"POP"];
        require(!pop.empty(),"Missing base label in "+file.string());
        saved.names.push_back(pop);
        bool fullPrior=false,foldPrior=false,hasGwas=false,hasPort=false;
        for(string kind:{"INDIVIDUAL","SUMSTATS","FOLDS","JOINT","INDIVIDUAL_PORT","SUMSTATS_PORT"}) {
            string entry=index[stem+kind+"_CONFIG"];
            if(entry.empty())continue;
            auto meta=modelFields(file.parent_path()/entry);
            require(meta["POP"]==pop,"Incorrect saved population for "+pop+".");
            const string binary=meta["MODEL_EFFECT"]=="LOGISTIC"?"1":meta["MODEL_BINARY"];
            if(binary=="0"||binary=="1") {
                require(outcome.empty()||outcome==binary,"The saved bases have inconsistent outcome types.");
                outcome=binary;
            }
            if(kind=="INDIVIDUAL"||kind=="SUMSTATS")fullPrior=true;
            // Older, unpaired summary priors can require a separate FOLDS entry.
            const bool fixed=(meta["MODEL_REFIT"]=="60chr"&&meta["MODEL_FOLDS"]=="0")||
                             (meta["MODEL_VERSION"]=="2"&&meta["MODEL_METHOD"]=="IndependentSummary");
            if(kind=="INDIVIDUAL"||kind=="FOLDS"||(kind=="SUMSTATS"&&fixed))foldPrior=true;
            if(!meta["MODEL_LD"].empty()) {
                const auto path=fs::path(meta["MODEL_LD"]);
                auto folder=(file.parent_path()/entry).parent_path()/path.parent_path();
                saved.ld[pop]=saved.originalLD[pop]=folder.lexically_normal().string();
            }
            if(kind!="FOLDS"&&kind!="JOINT"&&meta["MODEL_PORT"]!="empty"&&meta["MODEL_NO_LOCI"]!="1")hasPort=true;
            if(!hasGwas)hasGwas=savedCsInputs(file.parent_path()/entry,meta);
        }
        saved.rrIndiv&=fullPrior;saved.rrSummary&=foldPrior;
        saved.cs&=hasGwas;saved.port&=hasPort;
    }
    require(saved.cs||saved.rrIndiv||saved.rrSummary||saved.port,"No usable prior or portable weights. For CS, restore the saved GWAS summaries with SE and LD metadata.");
    s.savedOutcome=!outcome.empty();
    if(s.savedOutcome)s.outcome=outcome=="1"?"Binary (0/1)":"Quantitative";
    s.saved=saved;
}

// Materialize a per-study list only after confirmation. Do not filter reusable
// base priors on SNPs available in a future target.
inline void generateSNPs(Study s,const fs::path& file) {
    std::cout<<"Matching "<<s.pop<<" GWAS and LD marker IDs..."<<std::flush;
    auto files=filesFor(s);
    require(s.problem.empty(),s.problem);
    auto column=[&](string key){
        auto it=std::find(s.header.begin(),s.header.end(),s.columns.at(key));
        require(it!=s.header.end(),"Missing "+key+" column.");
        return size_t(it-s.header.begin());
    };
    const bool whole=s.layout=="One genome-wide file";
    auto id=column("SNPID"),chr=whole?column("CHR"):0;
    std::ofstream out(file);
    require(bool(out),"Cannot write "+file.string());
    size_t total=0;
    for(size_t j=0;j<files.size();++j) {
        std::unordered_map<string,int> panel;
        string line;
        for(int c=whole?1:int(j+1);c<=(whole?22:int(j+1));++c) {
            std::ifstream bim(fs::path(s.ld)/("chr"+std::to_string(c)+".bim"));
            while(std::getline(bim,line)) {
                auto f=bridge::fields(line);
                require(f.size()>=6 && f[0]==std::to_string(c),"Check marker records in chr"+std::to_string(c)+".bim");
                if(f[1]!="." && f[1]!="NA")panel.emplace(f[1],c);
            }
        }
        reader::InputLine input(files[j]);
        auto [h,sep]=headerOf(input);
        require(h==s.header,"GWAS header changed. Check "+files[j]);
        while(input.next(line)) {
            if(reader::trim(line).empty())continue;
            auto r=reader::tokens(line,sep);
            require(r.size()==h.size(),"Wrong number of fields in "+files[j]);
            auto it=panel.find(r[id]);if(it==panel.end())continue;
            if(whole) {
                auto c=reader::norm(r[chr]);if(c.rfind("CHR",0)==0)c.erase(0,3);
                if(c!=std::to_string(it->second))continue;
            }
            out<<r[id]<<'\n';++total;panel.erase(it);
        }
    }
    out.close();
    require(bool(out),"Cannot write "+file.string());
    require(total>0,"No shared IDs between "+s.pop+" GWAS and LD reference.");
    std::cout<<" "<<total<<" SNPs\n";
}
} // namespace gui
