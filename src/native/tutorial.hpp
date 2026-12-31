#pragma once
#include "cli_help.hpp"
#include "ld_labels.hpp"
#include <filesystem>
#include <fstream>
#include <cctype>
#include <cstdlib>
#include <set>
#include <sstream>
#include <vector>

int tutorialTarget(std::vector<std::string>& command, const std::string& repeat);

namespace tutorial {
using std::cout;
using std::string;

namespace fs=std::filesystem;
using Args=std::vector<string>;

// Only fixed menu choices reach the argument vectors, never terminal input.
inline string choice(const string& prompt, const Args& choices, size_t defaultIndex=0) {
    for (string answer;;) {
        cout << prompt << "\n> " << std::flush;
        if (!std::getline(std::cin,answer)) {cout << '\n'; return {};}
        const auto first=answer.find_first_not_of(" \t\r");
        answer=first==string::npos ? "" : answer.substr(first,answer.find_last_not_of(" \t\r")-first+1);
        if (answer.empty()) return choices.at(defaultIndex);
        auto key=[](const string& s) {
            string result;
            for (unsigned char c:s) if (!std::isspace(c)) result+=char(std::tolower(c));
            return result;
        };
        answer=key(answer);
        if (answer=="q" || answer=="quit" || answer=="exit") return {};
        if (answer=="individual") answer="indiv";
        if (answer=="skip") answer="continue";
        for (size_t i=0;i<choices.size();++i)
            if (answer==std::to_string(i+1) || answer==key(choices[i])) return choices[i];
        cout << "Choose 1 to " << choices.size() << ", or q to quit.\n";
    }
}

inline string joinNames(const Args& names, const string& separator=" + ") {
    string result;
    for (const auto& name:names) result+=(result.empty()?"":separator)+name;
    return result;
}

inline string config(string pop) {
    for (auto& c:pop) c=char(std::tolower(static_cast<unsigned char>(c)));
    return "data/"+pop+".config";
}

inline bool populations(string& target, Args& bases) {
    auto mode=choice("Step 1: Choose Study Populations\n"
                     "    1. AFR Target, EUR Base (default, press enter)\n"
                     "    2. Choose a target and one or two bases\n"
                     "    3. Use one target GWAS",{"default","custom","single"});
    if (mode.empty()) return false;
    if (mode=="default") {target="AFR"; bases={"EUR"}; return true;}
    const Args pops{"AFR","EUR","EAS"};
    target=choice("Choose the target population\n"
                  "  1. AFR (African)   2. EUR (European)   3. EAS (East Asian)",pops);
    if (target.empty()) return false;
    if (mode=="single") return true;
    for (const auto& pop:pops) if (pop!=target) bases.push_back(pop);
    const auto both=joinNames(bases);
    auto selected=choice("Choose the base population(s) for the "+target+" target\n"
                         "  1. "+bases[0]+"   2. "+bases[1]+"   3. "+both,{bases[0],bases[1],both});
    if (selected.empty()) return false;
    if (selected!=both) bases={selected};
    return true;
}

inline string baseTuning(const Args& bases) {
    const string label=joinNames(bases)+(bases.size()>1?" bases":" base");
    cout << "\nStep 2: Tuning the Base Population" << (bases.size()>1?"s":"") << "\n";
    auto method=choice("Which tuning data should we use for the "+label+"?\n"
                       "  1. Individual-level (press Enter)   2. Summary statistics   3. Automatic",
                       {"indiv","sumstats","auto"});
    if (method.empty()) return {};
    if (method=="sumstats")
        cout << "\nRR uses five paired priors for summary targets and one full refit for individual targets.\n";
    if (method=="auto")
        cout << "\nAutomatic checks each base independently. The sample bases have individual tuning data.\n";
    cout << "\nTo prepare the " << label << " for later use with RR or CS, we will use this command:\n";
    return method;
}

// Keep the displayed target and repeat commands on the same estimator path.
struct TargetOptions {
    string estimator,tuning;
    bool cross=false;
    bool choose(const string& target,const Args& bases) {
        const bool single=bases.empty();
        cout << "\nStep " << (single?2:3) << ": Scoring the Target Population\n";
        string prompt="How should we estimate SNP effects for "+target+"?\n"
                      "  1. Bayesian ridge regression (RR, press Enter)\n"
                      "  2. Continuous shrinkage (CS)";
        Args choices{"rr","cs"};
        if(!single) {
            choices.push_back("port");
            prompt+="\n  3. Direct port of saved base weights";
            if (bases.size()>1)prompt+=" (one score per base)";
        }
        estimator=choice(prompt,choices);
        if(estimator.empty())return false;
        if(estimator=="port") {
            cout << "\nTo apply unchanged base weights to " << target << " genotypes, we will use this command:\n";
            return true;
        }
        if(estimator=="cs") {
            cout << "\nCS estimates effects from GWAS summaries and LD.\n";
            if(!single)cout << "CS reuses the saved base GWAS inputs and re-estimates effects jointly.\n";
            tuning=choice("Choose the target data setting\n"
                          "  1. Summary statistics (press Enter)   2. Automatic",{"sumstats","auto"});
        } else {
            tuning=choice("Which tuning data should we use for "+target+"?\n"
                          "  1. Individual-level (press Enter)   2. Summary statistics   3. Automatic",
                          {"indiv","sumstats","auto"});
        }
        if(tuning.empty())return false;
        if(!single) {
            auto corr=choice("Estimate cross-population SNP-effect correlations?\n"
                             "  1. No (press Enter)   2. Yes",{"no","yes"});
            if(corr.empty())return false;
            cross=corr=="yes";
            if(estimator=="cs"&&!cross)cout << "CS will still share SNP-specific shrinkage across populations.\n";
        }
        cout << "\nTo score the " << target << " target with " << (estimator=="cs"?"CS":"RR")
             << " and evaluate it on separate individuals, we will use this command:\n";
        return true;
    }
    void append(Args& command,bool full=false)const {
        if(estimator=="port")command.push_back("--port");
        else {
            command.insert(command.end(),{full?"--targetTuneData":"--tuneData",tuning,"--estimator",estimator});
            if(cross)command.push_back("--crossCorrs");
        }
    }
};

inline bool boldCommands() {
    const char* term=std::getenv("TERM");
    const char* noColor=std::getenv("NO_COLOR");
    if ((term && std::string_view(term)=="dumb") || (noColor && *noColor)) return false;
#ifdef _WIN32
    DWORD mode=0;
    return GetConsoleMode(GetStdHandle(STD_OUTPUT_HANDLE), &mode) &&
           (mode & ENABLE_VIRTUAL_TERMINAL_PROCESSING);
#else
    return isatty(STDOUT_FILENO);
#endif
}

inline bool confirm(const Args& args) {
    const bool bold=boldCommands();
    cout << '\n';
    if (bold) cout << "\033[1m";
    cout << cli_help::prefix;
    for (size_t i=0;i<args.size();++i) cout << (i?" ":"") << args[i];
    if (bold) cout << "\033[0m";
    cout << "\n\nPress Enter to run, or q to quit.\n> " << std::flush;
    for (string answer; std::getline(std::cin,answer);) {
        if (answer.find_first_not_of(" \t\r")==string::npos) {cout << '\n' << std::flush;return true;}
        if (answer=="q" || answer=="Q" || answer=="quit" || answer=="exit") return false;
        cout << "Press Enter to run, or q to quit.\n> " << std::flush;
    }
    cout << '\n';
    return false;
}

// Fit the base in a separate process so the tutorial can run the target with fresh state.
inline bool execute(const Args& args) {
    Args cmd{executable};
    cmd.insert(cmd.end(),args.begin(),args.end());
    return host::launch(cmd);
}

inline string readFile(const string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("Cannot open "+path+". Start in the folder containing data/.");
    std::ostringstream content;
    content << f.rdbuf();
    if (!content) throw std::runtime_error("Cannot read "+path);
    return content.str();
}

// EUR has one sample. Split only the tutorial target, leaving base runs unchanged.
struct EurTarget {
    string folder,configText,tune,valid;
    void prepare(const string& dir) {
        folder=dir;
        std::istringstream cfg(readFile("data/eur.config"));
        string line;
        while (std::getline(cfg,line)) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            auto key=line.substr(0,line.find('='));
            if (key=="TUNING_PHENOTYPES") {
                std::istringstream phenos(readFile("data/"+line.substr(key.size()+1)));
                string row;
                std::getline(phenos,row);
                tune=valid=row+"\n";
                std::set<string> ids;
                while (std::getline(phenos,row)) {
                    std::istringstream record(row);
                    string fid,iid;
                    if (!(record>>fid>>iid) || !ids.insert(iid).second)
                        throw std::runtime_error("Expected unique EUR participant IDs");
                    (ids.size()%2 ? tune : valid)+=row+"\n";
                }
                if (ids.size()!=1000) throw std::runtime_error("Expected the bundled 1,000 EUR records");
                line="TUNING_PHENOTYPES=EUR_tune.dat\nVALIDATION_PHENOTYPES=EUR_valid.dat";
            } else if (key=="GENOTYPE_PREFIX" || key=="SUMSTATS_PREFIX" || key=="LD_PATH" || key=="SNP_FILE") {
                line.insert(key.size()+1,"../../data/");
            } else if (key=="VALIDATION_PHENOTYPES") {
                throw std::runtime_error("Expected the bundled data/eur.config");
            }
            configText+=line+"\n";
        }
        if (valid.empty()) throw std::runtime_error("Missing EUR sample in data/eur.config");
    }
    void save() const {
        auto write=[&](const string& name, const string& content) {
            std::ofstream file(folder+"/"+name);
            file << content;
            file.close();
            if (!file) throw std::runtime_error("Cannot write "+folder+"/"+name);
        };
        write("EUR_tune.dat",tune);
        write("EUR_valid.dat",valid);
        write("eur.config",configText);
    }
};

inline void explain(const string& path, bool target, const string& preview="") {
    std::istringstream input(preview.empty()?readFile(path):preview);
    cout << '\n' << path << "  (paths relative to this config)\n";
    string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty() || line.front()=='#') continue;
        const auto key = line.substr(0, line.find('='));
        string note = "Additional configuration setting";
        if (key == "POP") note = target ? "Target population" : "Base population";
        else if (key == "LDPOP") note = "Selects "+line.substr(key.size()+1)+"_IDs.txt in the LD folder";
        else if (key == "SSF-P") note = "GWAS p-value column";
        else if (key == "SSF-SNPID") note = "GWAS variant ID column";
        else if (key == "SSF-BETA") note = "GWAS effect size column";
        else if (key == "SSF-REF") note = "GWAS reference allele column";
        else if (key == "SSF-ALT") note = "GWAS effect allele column";
        else if (key == "LD_PATH") {
            auto folder=fs::path(path).parent_path()/line.substr(key.size()+1);
            note = "LD reference folder. "+ld_panel::summary(ld_panel::discover(folder.lexically_normal()));
        }
        else if (key == "SNP_FILE") note = "Variants to keep";
        else if (key == "SUMSTATS_PREFIX") note = "GWAS prefix before chromosome number";
        else if (key == "SUMSTATS_SUFFIX") note = "GWAS filename ending";
        else if (key == "SUMSTATS_SIZE") note = "GWAS sample size";
        else if (key == "GENOTYPE_PREFIX") note = "PLINK genotype file prefix";
        else if (key == "TUNING_PHENOTYPES") note = "Outcomes for tuning";
        else if (key == "VALIDATION_PHENOTYPES") note = "Separate outcomes to evaluate scores";
        cout << "  " << line << string(line.size() < 55 ? 55 - line.size() : 2, ' ') << "# " << note << '\n';
    }
}

inline bool unused(const string& path) {
    std::error_code ec;
    auto status=fs::symlink_status(path,ec);
    if (status.type()==fs::file_type::not_found) return true;
    if (ec) throw fs::filesystem_error("Cannot check tutorial output",path,ec);
    return false;
}

inline int run() try {
    // A launcher may point to the executable from outside its installation.
    auto home = plotting::folder();
    if (!home.empty() && fs::is_regular_file(home/"data/eur.config") &&
        fs::is_regular_file(home/"data/afr.config") && !fs::equivalent(home, fs::current_path())) {
        executable=(home/fs::path(executable).filename()).string();
        fs::current_path(home);
        cout << "Tutorial folder: " << home.string() << '\n';
    }
    cli_help::tutorial(false);
    string demo="tests/demo";
    for (int i=1; !unused(demo); ++i) demo="tests/demo-"+std::to_string(i);
    const string base=demo+"/base",out=demo+"/target";
    cout << "This tutorial relies on simulated data found in the local \"data/\" directory.\n"
         << "All outputs created here can be found in the local \"" << demo << "\" directory.\n\n";
    string pop;
    Args bases,files;
    if (!populations(pop,bases)) return 0;
    for (const auto& name:bases) {
        files.push_back(config(name));
        if (!fs::is_regular_file(files.back())) throw std::runtime_error("Missing base config "+files.back());
    }
    string targetFile=config(pop);
    if (!fs::is_regular_file(targetFile)) throw std::runtime_error("Missing target config "+targetFile);
    const bool split=pop=="EUR";
    EurTarget eur;
    const bool single=bases.empty();
    cout << "\nTarget: " << pop;
    if (!single) cout << "    " << (bases.size()>1?"Bases: ":"Base: ") << joinNames(bases);
    cout << '\n';
    if (split) {
        eur.prepare(demo);
        targetFile=eur.folder+"/eur.config";
        cout << "EUR target only: 500 people for tuning and 500 others for validation.\n";
    }
    for (;;) {
        auto view=single?choice("  1. View target config   "+targetFile+"\n  2. Continue (or press Enter)",
                                {"target","continue"},1):
                         choice(string("  1. View base config")+(files.size()>1?"s    ":"     ")+joinNames(files,", ")+
                         "\n  2. View target config   "+targetFile+
                         "\n  3. Continue (or press Enter)",{"base","target","continue"},2);
        if (view.empty()) return 0;
        if (view=="continue") break;
        if (view=="target") explain(targetFile,true,eur.configText);
        else for (const auto& file:files) explain(file,false);
        cout << '\n';
    }
    auto reserve=[&]() {
        // Reserve a fresh run only after the first command is confirmed.
        if (!fs::create_directories(demo))
            throw std::runtime_error(demo+" is already in use. Restart the tutorial to choose a new folder.");
        if (single) {
            // A single-population tutorial has no base index for tools plot to recognize.
            std::ofstream marker(demo+"/.tutorial");
            marker << "BridgePRS-2 tutorial\n";
            marker.close();
            if(!marker)throw std::runtime_error("Cannot mark tutorial folder "+demo);
        }
        if (split) eur.save();
    };
    Args target{"pipeline","target",targetFile};
    Args go{"pipeline","go","--config_files",targetFile};
    if(!single) {
        const string b=baseTuning(bases);
        if (b.empty()) return 0;
        Args train{"pipeline","base"};
        if (files.size()>1) train.push_back("--config_files");
        train.insert(train.end(),files.begin(),files.end());
        train.insert(train.end(),{"--tuneData",b,"--out",base});
        if (!confirm(train)) return 0;
        reserve();
        if (!execute(train)) return 1;
        const string model=base+"/base-model.config";
        if (!fs::is_regular_file(model)) {
            std::cerr << "Missing base model " << model << ". See " << base << "/logs/steps.log\n";
            return 1;
        }
        cout << "\nSaved the " << joinNames(bases) << " base model in " << model << ".\n";
        target.insert(target.end(),{"--model",model});
        go.insert(go.end(),files.begin(),files.end());
        go.insert(go.end(),{"--baseTuneData",b});
    }
    TargetOptions options;
    if(!options.choose(pop,bases))return 0;
    options.append(target);
    target.insert(target.end(),{"--out",out});
    if (!confirm(target)) return 0;
    if (single)reserve();
    options.append(go,!single);
    string rerun="tests/go";
    for (int i=1; !unused(rerun); ++i) rerun="tests/go-"+std::to_string(i);
    go.insert(go.end(),{"--out",rerun});
    return tutorialTarget(target,string(cli_help::prefix)+joinNames(go," "));
} catch (const std::exception& e) {
    std::cerr << "Tutorial: " << e.what() << '\n';
    return 1;
}
} // namespace tutorial
