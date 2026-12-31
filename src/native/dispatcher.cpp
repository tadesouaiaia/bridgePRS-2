#include "version.hpp"
#include "cli_help.hpp"
#include "bridge_stats.hpp"
#include "plot_command.hpp"
#include "tutorial.hpp"
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

int est_beta_bychr_main(int argc,char**argv);
int predict_bychr_main(int argc,char**argv);
int est_beta_InformPrior_bychr_main(int argc,char**argv);
#ifdef SUMMARY_BUILD
int pred_combine_main(int,char**,bool){std::cerr<<"Build full mode for individual-level combination\n";return 2;}
#else
int pred_combine_main(int argc,char**argv,bool prioronly);
#endif
int gwas_sumstats_main(int argc,char**argv);
int tune_sumstats_main(int argc,char**argv);
int split_sumstats_main(int argc,char**argv);
int genetics_main(std::string,int,char**);

int folds_main(std::string,int,char**);
int gui_main(int,char**);
int pipeline_main(int,char**);
std::string executable;
int main(int argc, char** argv) {
    executable=argv[0];
    if (argc >= 2 && std::string(argv[1]) == "gui") return gui_main(argc,argv);
    if (argc == 2 && std::string(argv[1]) == "tutorial") return tutorial::run();
    if (cli_help::show(argc,argv)) return 0;
    if(argc>=3 && std::string(argv[1])=="tools" && std::string(argv[2])=="plot")
        return plotting::cli(argc-3,argv+3);
    if(std::string(argv[1])=="tools")return pipeline_main(argc-2,argv+2);
    if(argc>=2&&(std::string(argv[1])=="setup"||std::string(argv[1])=="create-configs"||std::string(argv[1])=="check-requirements"))return pipeline_main(argc-1,argv+1);
    std::string alias;
    if(argc>1 && std::string(argv[1])=="call"){
        argv++;argc--;
        if(argc>1){
            alias=argv[1];
            if(alias=="est_beta_inform")alias="est_beta_InformPrior_bychr";
            if(alias=="est_beta")alias="est_beta_bychr";
            if(alias=="predict")alias="predict_bychr";
            if(alias=="summary"||alias=="sumstats_only"||alias=="evaluate"){
                argv[1]=const_cast<char*>(alias=="evaluate"?"evaluate":"summary");
                return pipeline_main(argc-1,argv+1);
            }
            argv[1]=alias.data();
        }
    }
#ifdef SUMMARY_BUILD
    if(argc==2 && std::string(argv[1])=="--version"){std::cout<<"bridge_cpp 0.4 summary-only research preview\n";return 0;}
    if(argc>=3 && std::string(argv[1])=="pipeline" && std::string(argv[2])=="go"){std::cerr<<"Build full mode for pipeline go\n";return 2;}
#endif
    if(argc>=2 && std::string(argv[1])=="pipeline")return pipeline_main(argc-2,argv+2);
    if(argc>=2){std::string op=argv[1];if(op=="make_sumstats_subset"||op=="all_snp_weights"||op=="pool_snp_scores")return folds_main(op,argc-2,argv+2);}
    if(argc>=2 && std::strcmp(argv[1],"gwas_sumstats")==0) return gwas_sumstats_main(argc-2,argv+2);
    if(argc>=2 && std::strcmp(argv[1],"tune_sumstats")==0) return tune_sumstats_main(argc-2,argv+2);
    if(argc>=2 && std::strcmp(argv[1],"split_sumstats")==0) return split_sumstats_main(argc-2,argv+2);
    if (argc >= 2 && std::strcmp(argv[1], "est_beta_bychr") == 0) return est_beta_bychr_main(argc-2, argv+2);
    if (argc >= 2 && std::strcmp(argv[1], "predict_bychr") == 0) return predict_bychr_main(argc-2, argv+2);
    if (argc >= 2 && std::strcmp(argv[1], "est_beta_InformPrior_bychr") == 0) return est_beta_InformPrior_bychr_main(argc-2, argv+2);
    if (argc >= 2 && std::strcmp(argv[1], "pred_combine_en") == 0) return pred_combine_main(argc-2, argv+2, false);
    if (argc >= 2 && std::strcmp(argv[1], "pred_combine_prior_only") == 0) return pred_combine_main(argc-2, argv+2, true);
    if (argc >= 2 && (std::strcmp(argv[1], "clump") == 0 || std::strcmp(argv[1], "score") == 0 || std::strcmp(argv[1], "blocks") == 0)) {
        return genetics_main(argv[1],argc-2,argv+2);
    }
    if (argc == 2 && std::strcmp(argv[1], "--version") == 0) {
        std::cout << "bridgePRS " BRIDGE_VERSION "\n";
        return 0;
    }
    std::cerr << "Usage: bridgePRS-2 call {summary|evaluate|est_beta_inform|make_sumstats_subset|all_snp_weights|pool_snp_scores|clump|score|blocks|est_beta_bychr|predict_bychr|est_beta_InformPrior_bychr|pred_combine_en|pred_combine_prior_only|gwas_sumstats|tune_sumstats|split_sumstats} [options]\n";
    return argc == 1 ? 0 : 2;
}
