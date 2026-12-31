#include "gui.hpp"
#include "gui_data.hpp"
#ifdef _WIN32
#include "gui_windows.hpp"
#elif defined(__APPLE__)
#include "gui_macos.hpp"
#else
#include "gui_gtk.hpp"
#endif

namespace gui {
static bool hasPhenotypeFiles(const Study& s) {
    return s.usesGenotypes() && !s.bed.empty() &&
           (!s.valid.empty() || (s.layout!=directLayout && !s.tune.empty()));
}
static Page population(Setup& run,int i) {
    auto& s=run.study[i];
    bool locked=i!=run.first() || (run.workflow==reuse && run.savedOutcome);
    bool skip=s.layout==directLayout;
    Strings layouts{"Per chromosome","One genome-wide file"};
    if(!i && run.workflow!=single && (run.workflow!=reuse||run.saved.port))layouts.push_back(directLayout);
    // Port always needs genotypes. A summary run can leave them out entirely.
    if(skip&&!s.usesGenotypes())s.bedLayout="Per chromosome";
    if(s.usesGenotypes())inspectBed(s);
    const bool perChr=s.layout=="Per chromosome";
    Page p{i?"Base population "+std::to_string(i):"Target population",
        skip?"Choose target genotypes for direct port. Validation phenotypes are optional.":
        perChr?"Select one numbered GWAS file. BridgePRS-2 finds the other chromosomes in that folder.":
               "Select one genome-wide GWAS file and check its chromosome column.",
        {{"Name",s.pop}}};
    auto& f=p.fields;
    if(!skip) {
        const auto labels=ld_panel::discover(s.ld);
        if(std::find(labels.begin(),labels.end(),s.ldpop)==labels.end())
            s.ldpop=ld_panel::match(labels,s.pop);
        f.push_back({"LD reference folder",s.ld,Folder,{},"Choose the folder containing the PLINK files and population ID lists."});
        f.push_back({"LD population",s.ldpop,LDChoice,labels,"Select the reference sample for this study. AFR selects AFR_IDs.txt."});
    }
    f.push_back({"Outcome",run.outcome,locked?Locked:Layout,{"Quantitative","Binary (0/1)"}});
    if(!skip)f.push_back({"Sample size",s.n,SampleSize});
    f.push_back({"GWAS layout",s.layout,Layout,layouts});
    if(!skip){
        f.push_back({"GWAS Summary Stats",s.gwas,GwasFile,{},
                     perChr?"Choose one numbered GWAS file":"Choose one genome-wide GWAS file"});
        f.push_back({"",s.fileStatus,FileStatus});
        for(auto& [key,title]:requiredColumns)f.push_back({title,s.columns[key],Column,s.header});
        if(!perChr)f.push_back({"Chromosome",s.columns["CHR"],Column,s.header});
        // Optional columns are auto-detected. Ask for a mapping only when it needs attention.
        for(auto& key:s.ambiguous) {
            if(key=="CHR"&&!perChr)continue;
            if(std::none_of(requiredColumns.begin(),requiredColumns.end(),
                            [&](const auto& item){return item.first==key;}))
                f.push_back({key,s.columns[key],Column,s.header});
        }
        if(!s.header.empty()&&!s.inferred.count("SE")&&!s.ambiguous.count("SE")) {
            auto options=s.header;options.insert(options.begin(),"");
            f.push_back({"SE (optional)",s.columns["SE"],Choice,options});
        }
        if(run.outcome=="Binary (0/1)") {
            f.push_back({"Effect scale",s.scale,Choice,{"Detect from header","LINEAR","LOGISTIC","OR"}});
            f.push_back({"Discovery cases",s.cases,Edit,{},"Leave blank if supplied in the GWAS."});
            f.push_back({"Discovery controls",s.controls,Edit,{},"Leave blank if supplied in the GWAS."});
        }
        f.push_back({"Common SNP list",s.snps,File});
    }
    Strings genotypeLayouts{"Per chromosome",genomeSet};
    if(!skip)genotypeLayouts.insert(genotypeLayouts.begin(),noGenotypes);
    f.push_back({"Genotype layout",s.bedLayout,Layout,genotypeLayouts});
    if(s.usesGenotypes()) {
        f.push_back({"Genotypes (.bed)",s.bed,BedFile,{},
                     s.bedLayout==genomeSet?"Choose one genome-wide .bed file":"Choose one numbered .bed file"});
        f.push_back({"",s.bedStatus,FileStatus});
        if(!skip)f.push_back({"Tuning phenotypes",s.tune,File});
        if(!i)f.push_back({"Validation phenotypes",s.valid,File});
        // The command uses one phenotype column across all active studies.
        bool shared=std::any_of(run.study.begin()+run.first(),run.study.begin()+i,hasPhenotypeFiles);
        f.push_back({"Phenotype column",run.trait,shared?Locked:Edit,{},
                     "Use the same column name in all phenotype files."});
    }
    if(i && i>=run.count && i<3)p.extra="Add another base";
    if(i>1)p.removeBase=i>run.count?"Cancel adding base":"Remove this base";
    if(i && i<run.count)p.next="Next (base "+std::to_string(i+1)+")";
    return p;
}
static Page methods(Setup& s) {
    const bool reuseModel=s.workflow==reuse,one=s.workflow==single;
    Page p{"Analysis settings","",{},"Review Settings and Run"};
    string ignored;
    for(int i=s.first();i<=s.last();++i) {
        auto& study=s.study[i];
        if(!study.usesGenotypes()&&(!study.tune.empty()||!study.valid.empty()))
            ignored+=(ignored.empty()?"":", ")+study.pop;
    }
    if(!ignored.empty())p.tip="Warning: "+ignored+" phenotypes without genotypes will be ignored for tuning and validation.";
    auto& f=p.fields;
    auto keep=[](string& current,const Strings& allowed) {
        if(std::find(allowed.begin(),allowed.end(),current)==allowed.end())current=allowed.at(0);
    };
    bool standardErrors=!reuseModel||s.saved.cs;
    for(int i=s.first();i<=s.last();++i) {
        auto& study=s.study[i];
        if(study.layout!=directLayout&&study.columns["SE"].empty()&&!study.inferred.count("SE"))
            standardErrors=false;
    }
    if(s.hasBase()) {
        bool allIndiv=true,anyIndiv=false;
        for(int i=1;i<=s.count;++i) {
            allIndiv&=s.canTune(i);
            anyIndiv|=s.canTune(i);
        }
        Strings available{automatic};
        if(allIndiv)available.push_back(indiv);
        available.push_back(summary);
        keep(s.baseMethod,available);
        f.push_back({s.workflow==base?"Tuning data":"Base tuning data",s.baseMethod,Layout,available,
            "Automatic checks each base independently for genotypes and tuning phenotypes."});
        if(s.workflow==base) {
            if(s.baseMethod==summary||(s.baseMethod==automatic&&!anyIndiv)) {
                f.push_back({"Separate port tuning",s.portable,Choice,{"No","Yes"},
                    "Optionally optimize a separate score for direct portability."});
            }else s.portable="No";
        }
    }
    if(s.workflow!=base) {
        const bool noGwas=s.study[0].layout==directLayout;
        const bool hasPort=s.study[0].usesGenotypes()&&!one&&(!reuseModel||s.saved.port);
        const bool hasData=s.canTune(0);
        const bool hasRR=!reuseModel||s.saved.rrSummary||(hasData&&s.saved.rrIndiv);
        const bool hasCS=standardErrors;
        if(noGwas)s.operation=port;
        else if(!hasPort)s.operation=fit;
        else if(!hasRR&&!hasCS)s.operation=port;
        if(hasPort) {
            if(noGwas||(!hasRR&&!hasCS))f.push_back({"Target operation",s.operation,Locked});
            else f.push_back({"Target operation",s.operation,Layout,{fit,port}});
        }
        if(s.operation==port) {
            s.cross="No";s.targetMethod=automatic;s.estimator=rr;
        } else {
            Strings estimators;
            if(hasRR)estimators.push_back(rr);
            if(hasCS)estimators.push_back(cs);
            require(!estimators.empty(),"The saved base requires target tuning records or portable weights.");
            keep(s.estimator,estimators);
            const bool useCS=s.estimator==cs;
            Strings available{automatic};
            if(!useCS&&hasData&&(!reuseModel||s.saved.rrIndiv))available.push_back(indiv);
            if(useCS||!reuseModel||s.saved.rrSummary)available.push_back(summary);
            keep(s.targetMethod,available);
            f.push_back({s.workflow==full?"Target tuning data":"Tuning data",s.targetMethod,Layout,available});
            f.push_back({"SNP-effect estimator",s.estimator,Layout,estimators,
                "RR uses Bayesian ridge regression and, for cross-population prediction, informative priors estimated from base GWAS. "
                "CS uses adaptive SNP-specific continuous shrinkage and can share shrinkage information across multiple GWAS."});
            if(one||!standardErrors)s.cross="No";
            f.push_back({"Estimate cross-population effect correlations",s.cross,(one||!standardErrors)?DisabledCheck:Check,{},
                one?"Add a base GWAS to estimate cross-population correlations.":
                !standardErrors?"Effect correlations require a standard error (SE) column in every GWAS.":
                "Estimates relationships between SNP effects across GWAS and uses these relationships to inform effect estimation."});
        }
        if(reuseModel&&s.operation!=port)for(auto& panel:s.saved.ld)
            f.push_back({panel.first+" LD folder",panel.second,Folder,{},
                "Use the same LD panel in its new location if it moved. Only CS and RR with cross-population correlations use this setting."});
    }
    f.push_back({"CPU cores",s.cores});
    return p;
}
Strings wizard(const string& exe,Dialog show) {
    Setup s;prefill(s,exe);
    const auto initial=s.study;
    enum Step { Start,Population,Model,Settings,Review } step=Start;
    int i=0;
    string error;
    bool inDialog=false;
    for(;;) {
        auto ask=[&](Page page) {
            page.error=error;error.clear();
            inDialog=true;
            auto action=show(page);
            inDialog=false;
            if(action!=Cancel&&action!=RemoveBase)for(auto& f:page.fields)if(f.kind!=Preview)f.value=clean(f.value);
            return action;
        };
        try {
            if(step==Start) {
                auto suggested=nextOutput(s.parent);
                const auto previous=s.workflow;
                auto a=ask({"Set up a run","Choose a workflow and where to save it. Select Next to enter study data.",
                         {{"Workflow",s.workflow,Workflows,workflows},{"Save inside",s.parent,Folder},{"New run folder",s.name}},
                         "Next","","",false});
                if(a==Cancel)return {};
                require(workflowInputs.count(s.workflow),"Choose a workflow.");
                if(s.name==suggested)s.name=nextOutput(s.parent);
                s.destination();
                if(previous!=s.workflow) {
                    s.operation=fit;s.estimator=rr;s.cross="No";
                    s.baseMethod=s.targetMethod=automatic;s.portable="No";
                    if(s.study[0].layout==directLayout)s.study[0].layout="Per chromosome";
                }
                i=s.first();
                step=s.workflow==reuse?Model:Population;
            } else if(step==Model) {
                auto a=ask({"Saved base model","Choose the base-model.config from a previous base run. One file can represent several bases.",
                            {{"Base configuration",s.model,File}}});
                if(a==Cancel)return {};
                if(a==Back){step=Start;continue;}
                readModel(s);
                if(!s.saved.port&&s.study[0].layout==directLayout)s.study[0].layout="Per chromosome";
                step=Population;
            } else if(step==Settings) {
                auto a=ask(methods(s));
                if(a==Refresh)continue;
                if(a==Cancel)return {};
                if(a==Back){step=Population;continue;}
                number(s.cores,"CPU cores");
                for(int j=s.first();j<=s.last();++j) {
                    try {s.config(j);}
                    catch(const std::exception&) {i=j;step=Population;throw;}
                }
                s.build(exe);
                step=Review;
            } else if(step==Population) {
                auto& study=s.study[i];
                inspect(study);
                const auto oldLayout=study.layout,oldFile=study.gwas,oldBed=study.bed;
                auto a=ask(population(s,i));
                if(a==Cancel)return {};
                if(a==RemoveBase) {
                    require(i>1&&s.hasBase(),"Only additional bases can be removed.");
                    // Discard a draft or close the gap left by an accepted base.
                    if(i<=s.count) {
                        for(int j=i;j<s.count;++j)s.study[j]=std::move(s.study[j+1]);
                        --s.count;
                    }
                    s.study[s.count+1]=initial[s.count+1];
                    --i;
                    continue;
                }
                if(a==Back) {
                    if(!i && s.workflow==reuse)step=Model;
                    else if(i==s.first())step=Start;
                    else --i;
                    continue;
                }
                // A chromosome file is not a genome-wide file, even if its header contains CHR.
                if(oldLayout!=study.layout && study.layout!=directLayout && study.gwas==oldFile &&
                   study.inspected!=signature(study))study.gwas.clear();
                // Deleting the .bed path also opts out of all individual records.
                if(study.layout!=directLayout && study.bed.empty() &&
                   (a!=Refresh||!oldBed.empty()))study.bedLayout=noGenotypes;
                bool changed=study.inspected!=signature(study);
                if(a==Refresh || (changed && study.layout!=directLayout)) {
                    inspect(study);
                    if(!study.problem.empty() && !study.gwas.empty() && study.layout!=directLayout)error=study.problem;
                    continue;
                }
                checkData(study);
                if(hasPhenotypeFiles(study))s.checkTrait();
                for(int j=s.first();j<i;++j) {
                    const auto& other=s.study[j].pop;
                    require(!std::equal(other.begin(),other.end(),study.pop.begin(),study.pop.end(),
                            [](unsigned char x,unsigned char y){return std::tolower(x)==std::tolower(y);}),
                            "Choose different labels for the target and each base.");
                }
                if(!i) {
                    s.operation=study.layout==directLayout?port:fit;
                    if(s.workflow==reuse)for(auto& name:s.saved.names)
                        require(name!=study.pop,"Choose a target label different from saved base "+name+".");
                    if(s.workflow==reuse&&!s.saved.rrSummary&&!s.saved.port) {
                        const bool csReady=s.saved.cs&&(!study.columns["SE"].empty()||study.inferred.count("SE"));
                        require(csReady||(s.saved.rrIndiv&&s.canTune(0)),
                               "This model needs a GWAS standard error (SE) for CS or eligible individual tuning records for RR.");
                    }
                }
                // Only a validated Next or Add accepts this page. Going back from
                // a draft keeps the edits available without adding it to the run.
                if(i>s.count)s.count=i;
                if(a==Extra)require(i && i==s.count && i<3,"You can add up to three base populations.");
                if(a==Extra || i<s.last()) {
                    ++i;
                    auto& next=s.study[i];
                    if(next.ld.empty())next.ld=study.ld;
                    // Each population gets its own optional QC selection.
                } else step=Settings;
            } else {
                auto plan=s.build(exe);
                Page review{"Review Settings","",{},"Run","Save Config Files and Exit"};
                Strings names;
                for(int j=s.first();j<=s.last();++j) {
                    auto& study=s.study[j];
                    const auto path=plan.configs.at(j-s.first()).first.string();
                    if(study.defaultPath.empty()||study.saveAs==study.defaultPath)study.saveAs=path;
                    study.defaultPath=path;
                    const auto label=!j?string("Target config path"):s.count==1?string("Base config path"):
                                     "Base "+std::to_string(j)+" config path";
                    review.fields.push_back({label,study.saveAs,ConfigPath});
                    names.push_back(study.saveAs);
                }
                review.commandPreview=[&](const Strings& paths){return plan.preview(paths);};
                string preview=plan.preview(names);
                review.fields.push_back({"Command",preview,Preview});
                auto a=ask(review);
                if(a==Cancel)return {};
                if(a==Back){step=Settings;continue;}
                if(a!=Next&&a!=Extra)continue;
                for(int j=s.first();j<=s.last();++j)names[j-s.first()]=s.study[j].saveAs;
                plan.setPaths(names);
                plan.save();
                for(auto& config:plan.configs)std::cout<<"Saved "<<config.first.string()<<"\n";
                std::cout<<"Saved "<<(plan.folder/"command.txt").string()<<"\n\n"<<plan.command()<<"\n\n"<<std::flush;
                return a==Next?plan.args:Strings{};
            }
        } catch(const std::exception& e) {
            if(inDialog)throw;
            error=e.what();
            if(step==Review&&fs::exists(fs::path(s.parent)/s.name))step=Start;
            std::cerr<<"BridgePRS-2 GUI: "<<error<<"\n";
        }
    }
}
}
int gui_main(int argc,char** argv) {
    if(argc>2) {
        std::cout<<"Usage: "<<argv[0]<<" gui\n"
                 <<"Choose study files and preview the population configs and pipeline command.\n"
                 <<"Enter the target first for a full run. Choose tuning data separately for each stage.\n"
                 <<"Choose RR or CS when fitting the target.\n"
                 <<"CS uses summary statistics. Cross-population correlations require a base GWAS.\n"
#ifdef _WIN32
                 <<"Open from PowerShell in a Windows desktop session.\n";
#elif defined(__APPLE__)
                 <<"Open from a macOS desktop terminal. The GUI uses AppKit.\n";
#else
                 <<"Open from a Linux desktop terminal. The GUI uses GTK 3.\n";
#endif
        return argc==3 && (std::string(argv[2])=="--help"||std::string(argv[2])=="-h")?0:2;
    }
    try {
        gui::Window window;
        auto args=gui::wizard(argv[0],[&](gui::Page& p){return window.show(p);});
        if(args.empty())return 0;
        std::vector<char*> cmd;
        for(size_t j=1;j<args.size();++j)cmd.push_back(args[j].data());
        cmd.push_back(nullptr);
        gui::Result result;
        gui::RunOutput output([&]{return guiPipeline(int(cmd.size())-1,cmd.data(),result);});
        std::string log;
        gui::Page running{output.title(),"",{{"Output",log,gui::Preview}},"Hide"};
        running.back=false;
        running.progress=&output;
        window.show(running);
        const int status=output.wait();
        if(!status){
            gui::Page completed{"Completed",result.warning,{{"Results folder",result.folder,gui::Locked}},"Close"};
            if(!result.pdf.empty())completed.fields.push_back({"PDF report",result.pdf,gui::Locked});
            completed.back=false;
            completed.result=&result;
            window.show(completed);
        }
        return status;
    } catch(const std::exception& e) {
        std::cerr<<"BridgePRS-2 GUI: "<<e.what()<<"\n";return 1;
    }
}
