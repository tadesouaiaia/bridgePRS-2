#pragma once
#include <algorithm>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <string>
#include <string_view>

// Keep the pictures and help text inside the executable. No dependency on
// terminal escape codes, character encodings, the working directory or Python.
namespace cli_help {
using std::string;
using std::string_view;
using std::cout;

#ifdef _WIN32
constexpr char prefix[] = ".\\bridgePRS-2.exe ";
constexpr char continuation = '`';  // PowerShell
#else
constexpr char prefix[] = "./bridgePRS-2 ";
constexpr char continuation = '\\';
#endif
constexpr char website[] = "Please see our website at www.bridgePRS.net";
constexpr char line[] = "------------------------------------------------------------------------";

// Original suspension bridge, with a smaller mermaid among the waves.
constexpr char welcome[] = R"bridge(                            WELCOME TO
   ^^      ..               BRIDGE PRS 2                      ..
            []                                       []
          .:[]:_          ^^                       ,:[]:.
        .: :[]: :-.                             ,-: :[]: :.
      .: : :[]: : :`._                       ,.': : :[]: : :.
    .: : : :[]: : : : :-._               _,-: : : : :[]: : : :.
_..: : : : :[]: : : : : : :-._________.-: : : : : : :[]: : : : :-._
_:_:_:_:_:_:[]:_:_:_:_:_:_:_:_:_:_:_:_:_:_:_:_:_:_:_:[]:_:_:_:_:_:_
!!!!!!!!!!!![]!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!![]!!!!!!!!!!!!!
^^^^^^^^^^^^[]^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^[]^^^^^^^^^^^^^
            []               .-*-.                   []
            []            \ ( o o )       _   _      []
            []             \ )\_/((      / \_/ \     []
 ~~^-~^_~^~/  \~^-~^~_~^-~  \_*_/ )      '._ _.' ~^~/  \~^-~_~^-~~-
  ~ _~~- ~^-^~-^~~- ^~_^-~  (vvv'-.______.' /   ~^-^~~-_^-~ ~^
     ~-  ^_  ~^ -  ^~ _ - ~  '._vvvvvvvv_.-'  ~^ - _ ~ - _ ~~^ -
)bridge";

constexpr char tutorial_scene[] = R"art(                        BRIDGE PRS 2    /    TUTORIAL
         _   _    .-.           \   |   /          .-.       _   _
   _  --' '-' '-- | |            .-----.           | |      ' '-'
 -' '-.         ,'| |\_       --(       )--      _/| |\        _   _
          _..--'  | |  '--.._____'.___.'_____..-'  | | '--.._ ' '-'
    _..--' |  |  | | |  |  |  |  |  |  |  |  |  |  | |  |  | '--.._
  ================| |==============================| |===============
    ~    ~       _|_|_      .-.*-.     ~      ~   _|_|_    ~    ~
       ~    ~         ~    / ,-.  \        ~          ~   ~
  ~            ~       \o ( (o o)  )                 __   __     ~
        ~  ~            \  )\_~/  (    ~            /  \_/  \
    ~           ~        '/\   /\  )      ~   ~     '._   _.'
  ~     ~      ~    ~    (  \*/  \/__                / /      ~
       ~    ~      ~     ~  /vvv\    ~   ~    ~   _.' /   ~
   ~     ~     ~     ~     (vvvvv'-._________.-~vvv.-'  ~     ~
      ~     ~     ~     ~   '-.vvvvvvvvvvvvvvvv.-'    ~    ~
          ~     ~     ~    ~   '~~~~~~~~~~~~~~'   ~      ~
)art";

constexpr char pipeline_scene[] = R"art(                        BRIDGE PRS 2    /    PIPELINE
      \  |  /       .-.                              .-.        _   _
       .---.        | |                              | |     --' '-' '--
    --(     )--   ,'| |\-._                      _.-'| |\.        _   _
       \---'   .-'  | | |  \--.______________.--'  | | | |  \-.  ' '-'
  _..---'  _.-'  |  | | |  |  |  |  |  |  |  |  |  | | | |  |  \-._
 =========+=========| |==============================| |===============+
    ~     ~     ~  _|_|_        __|___     ~        _|_|_     ~      ~
  ~    ~     ~    ~      ~   __/[] [] \___   ~     ~   ~   ~     ~
    ~      ~    ~      ~  ~  \___________/  ~  ~        ~     ~    ~
)art";

constexpr char call_scene[] = R"art(                          BRIDGE PRS 2    /    CALL
     *      .    _..._          .         *      .          .      *
          .    .::::'     *         .         .       *        .
    .         |::::.          .           *      _.._        *      .
         *      \':::'    .       *        .    _/____\_    .     *
  .__.____.____.____.____.____.____.____.____.____.____.____.____.__.
  |__|____|____|____|____|____|____|____|____|____|____|____|____|__|
  |_.'  \'.__.'  \'.__.'             \'.__.'  \'.__.'  \'.__.'  \'._|
   /      \  /      \  /     |\        \  /      \  /      \  /      \
  |        ||        ||     /| \        ||        ||        ||        |
 ~~~  ~  ~~~~~   ~  ~~~~   /_|__\   ~  ~~~~   ~  ~~~~  ~   ~~~~    ~~~
   ~  ~       ~   ~     ~ \______/ ~   ~      ~        ~     ~    ~
)art";

constexpr char tools_scene[] = R"art(                         BRIDGE PRS 2    /    TOOLS
            /\                  _   _             .+------------------+
           /__\      _   _   --' '-' '--         /|\/\/\/\/\/\/\/\/\/|
       ====|[]|==== ' '-' '                     /_|__________________|
          [====]                                  |X|             |
           |  |      /\    /\    /\    /\    /\   |X|    /\       J
          / [] \    /__\__/__\__/__\__/__\__/__\__|X|___/__\________
   ______/______\___|___________|___________|_____|X|_______________|
 ~~~     ~  ~      _|_   ~     _|_    ~    _|_   _|X|_   ~    ~
    ~  ~     ~  ~       ~   ~        ~   ~       ~      ~   ~   ~
)art";

struct Command {
    const char* name;
    const char* description;
    const char* example;
    const char* details;
    bool extendedOnly = false;
};
constexpr char setup_example[] = "--config_files data/afr.config data/eur.config --full-check -o plan";
constexpr char setup_details[] =
    "Supply target then base configs, or use --targetDir DIR and --baseDir DIR.\n"
    "Inspect plan/run-command.txt after setup. Add --full-check to scan all rows.\n"
    "Use --tuneData and, for targets, --estimator rr or cs. Only analyses with\n    bases can estimate effect correlations using --crossCorrs.";
constexpr char summary_example[] =
    "--config_files data/afr.config data/eur.config --tuneData sumstats --seed 610041 --folds 5 -o summary";
constexpr char summary_details[] =
    "Supply the target GWAS config first, then the base configs.\n"
    "Use call evaluate on summary/AFR/snp_weights_weighted_model.dat.\n"
    "Use beta3 for the combined score. Empty folds are reported and skipped.";
constexpr char single_check[] = "--config_files data/eur.config --stage base -o base-check";
constexpr char multi_check[] = "--config_files data/afr.config data/eur.config -o input-check";
constexpr char check_details[] =
    "Supply the target config first, then up to three bases. Use --stage base\n"
    "for base configs alone. Review the output logs for missing files and allele checks.";
constexpr Command pipelines[] = {
    {"go", "Fit a target alone or with up to three bases (alias full).",
     "--config_files data/afr.config data/eur.config",
     "List the target config first, then up to three base configs.\n"
     "The demo uses a EUR base to predict scores in the AFR target."},
    {"base", "Save one to three bases in one model file.",
     "data/eur.config --tuneData indiv --out base-model",
     "Fit one to three bases. With one config you may omit --config_files.\n"
     "Supply only base configs. Keep the output folder to reuse it across targets."},
    {"target", "Fit one population alone or use saved bases.",
     "data/afr.config --tuneData indiv --out single-fit",
     "Supply one target config. You may omit --config_files.\n"
     "For transfer, add one base-model.config covering all the saved bases."}
};
constexpr char saved_example[] =
    "data/afr.config --model base-model/base-model.config --out target-fit";

inline string stageUsage(string_view stage) {
    const string cmd = string(prefix) + "pipeline " + string(stage) + " --config_files ";
    if (stage == "base") return cmd + "BASE [BASE ...] -o DIR";
    if (stage == "target") return cmd + "TARGET [--model FILE] [-o DIR]";
    if (stage == "go" || stage == "full") return cmd + "TARGET [BASE ...] [-o DIR]";
    return {};
}

constexpr Command tools[] = {
    {"make-config", "Create a population config from file paths.",
     "--pop AFR --sumstats-prefix data/pop_AFR/sumstats/AFR.chr --sumstats-suffix .glm.linear.gz "
     "--sumstats-size 20000 --ld-path data/1000G_sample --snp-file data/qc_snplist.txt -o AFR.config",
     "Name a population with --pop. For one GWAS file use --sumstats-file.\n"
     "For individual tuning add --genotype-prefix and --tuning-phenotypes.\n"
     "For optional evaluation add --validation-phenotypes."},
    {"setup", "Check inputs and save the command for a run.",
     setup_example, setup_details},
    {"plot", "Regenerate the PDF for a completed run.",
     "tests/out", "Usage: tools plot RUN [--out DIR] [--comparison-only]\n"
     "Reads the fitted model and scores from the run directory.\n"
     "The pipeline saves BridgePRS-2_run.pdf in the run folder automatically.\n"
     "Repeating the command saves a numbered copy."},
    {"check-requirements", "Check the runtime and available resources.",
     "", "Prints system information to the terminal.\n"
         "Add --config_files TARGET BASE to check the corresponding inputs.", true},
    {"create-configs", "Create configs from population directories.",
     "--data study -o configs",
     "Use a directory such as study/pop_AFR and study/pop_EUR. This example\n"
     "expects your study layout. Review the files in configs before fitting.", true},
    {"check-pop", "Validate one population.",
     single_check, "Use --stage base for a base GWAS. Inspect base-check/logs for details.", true},
    {"check-pops", "Check several populations together.",
     multi_check, check_details, true},
    {"check-data", "Check inputs before fitting a model.",
     multi_check, check_details, true},
    {"reformat-sumstats", "Normalize discovery summary statistics.",
     "--config_files data/afr.config data/eur.config -o normalized",
     "Supply one or more population configs. This writes chromosome files\n"
     "under normalized/inputs for the discovery studies.", true}
};
constexpr char split_example[] =
    "--config_files data/afr.config data/eur.config --baseTuneData sumstats "
    "--targetTuneData indiv --seed 610041 --folds 5 -o mixed";
constexpr Command calls[] = {
    {"evaluate", "Apply SNP weights and optionally assess a score.",
     "--weights fit/prs-combined_AFR-EUR/AFR_weighted_combined_snp_weights.dat "
     "--column effect --bfile data/pop_AFR/genotypes/chr --pheno data/pop_AFR/phenotypes/AFR_valid.dat --phenotype y "
     "--out scores.dat",
     "First run the pipeline go example. This writes scores.dat with one row\n"
     "per person. Omit --pheno and --phenotype for scoring alone."},
    {"clump", "Group nearby variants around lead SNPs.",
     "--bfile data/1000G_sample/chr1 --keep data/1000G_sample/EUR_IDs.txt --clump data/pop_EUR/sumstats/EUR.chr1.glm.linear.gz "
     "--clump-snp-field ID --clump-field P --clump-p1 0.1 --out leads",
     "Use chromosome-matched genotypes and GWAS rows. See leads.clumped."},
    {"blocks", "Identify linkage disequilibrium blocks.",
     "--bfile data/1000G_sample/chr20 --keep data/1000G_sample/EUR_IDs.txt --blocks --out eur-blocks",
     "Supply a PLINK genotype prefix and optional --keep sample file.\n"
     "The output files begin with eur-blocks. The block span defaults to 500 kb."},
    {"score", "Score a PLINK genotype file using allele weights.",
     "--bfile data/pop_AFR/genotypes/chr1 --score "
     "fit/prs-combined_AFR-EUR/AFR_weighted_combined_snp_weights.dat "
     "1 2 4 header sum --out chr1-scores",
     "First run the pipeline go example. The numbers select the SNP, effect\n"
     "allele and weight columns, counted from 1. See chr1-scores.profile."},
    {"est_beta", "Estimate SNP effects within clumps.",
     "--clump.stem fit/prs-single_AFR/clump/AFR_clump --beta.stem estimates/AFR "
     "--bfile data/1000G_sample/chr --ld.ids data/1000G_sample/AFR_IDs.txt "
     "--sumstats fit/inputs/AFR/chr --by.chr.sumstats .tsv.gz "
     "--sumstats.snpID ID --sumstats.allele1ID A1 --sumstats.allele0ID REF "
     "--sumstats.betaID BETA --sumstats.P P --strand.check 1",
     "First run the pipeline go example. Read the per-chromosome clumps and\n"
     "normalized GWAS files. Write effect estimates under estimates."},
    {"est_beta_inform", "Estimate target effects using a base prior.",
     "--prior summary/EUR/fold1/prior/EUR_prior "
     "--param.file summary/EUR/fold1/prs_sumstats/best_model_params.dat "
     "--beta.stem informed/AFR --fst 0.1 --N.pop1 80000 --N.pop2 20000 "
     "--bfile data/1000G_sample/chr --ld.ids data/1000G_sample/AFR_IDs.txt --strand.check 1 "
     "--sumstats summary/AFR/fold1/sumstat_subset/chr --by.chr.sumstats .dat.gz "
     "--sumstats.snpID SNP --sumstats.betaID BETA --sumstats.P P "
     "--sumstats.allele1ID ALLELE1 --sumstats.allele0ID ALLELE0",
     "First run the call summary example. Use its first base fold and\n"
     "corresponding target fold. Write target effect estimates under informed."},
    {"predict", "Generate candidate predictions.",
     "--beta.stem fit/prs-single_AFR/beta/AFR_beta --out.file predictions/AFR "
     "--bfile data/pop_AFR/genotypes/chr --test.data data/pop_AFR/phenotypes/AFR_test.dat --valid.data data/pop_AFR/phenotypes/AFR_valid.dat "
     "--pheno.name y --strand.check 1",
     "First run the pipeline go example. Use separate tuning and validation\n"
     "samples. The prediction files begin with predictions/AFR."},
    {"pred_combine_en", "Combine candidate predictions across models.",
     "--models1 fit/prs-single_AFR/beta/AFR_beta "
     "--models2 fit/prs-prior_AFR-EUR/beta/AFR_beta "
     "--pred1 fit/prs-single_AFR/predict/AFR_predict "
     "--pred2 fit/prs-prior_AFR-EUR/predict/AFR_predict "
     "--test.data data/pop_AFR/phenotypes/AFR_test.dat --valid.data data/pop_AFR/phenotypes/AFR_valid.dat "
     "--pheno.name y --outfile combined",
     "First run the pipeline go example. Pair each model prefix with its\n"
     "prediction prefix. The output files begin with combined."},
    {"pred_combine_prior_only", "Combine prior-based predictions only.",
     "--models1 fit/prs-prior_AFR-EUR/beta/AFR_beta "
     "--pred1 fit/prs-prior_AFR-EUR/predict/AFR_predict "
     "--test.data data/pop_AFR/phenotypes/AFR_test.dat --valid.data data/pop_AFR/phenotypes/AFR_valid.dat "
     "--pheno.name y --outfile prior-only",
     "First run the pipeline go example. Supply just one set of prior models\n"
     "and predictions. The output files begin with prior-only."},
    {"gwas_sumstats", "Compute quantitative GWAS summary statistics.",
     "--bfile data/pop_AFR/genotypes/chr --pheno data/pop_AFR/phenotypes/AFR_test.dat --pheno.name y --out gwas/chr",
     "This standalone example uses the simulated tuning sample as a toy GWAS.\n"
     "Keep samples separate in a real study. Output files begin with gwas/chr."},
    {"split_sumstats", "Split base summaries into training and tuning.",
     "--sumstats mixed/build-model_EUR/split_input/chr --suffix .gz "
     "--train split/train.chr --tune split/tune.chr --train.fraction 0.8 "
     "--seed 610041 --bfile data/1000G_sample/chr --ld.ids data/1000G_sample/EUR_IDs.txt",
     "Run the mixed example in pipeline go --help first. Use its prepared\n"
     "base summaries to write training and tuning files under split."},
    {"tune_sumstats", "Select a base model using tuning summaries.",
     "--beta.stem mixed/build-model_EUR/predict/pumas/split_1/beta/EUR_beta "
     "--tuning.sumstats mixed/build-model_EUR/predict/pumas/split_1/tune.chr "
     "--out.file tuning/EUR --bfile data/1000G_sample/chr --ld.ids data/1000G_sample/EUR_IDs.txt",
     "Run the mixed example in pipeline go --help first. Use the matching\n"
     "effects and tuning summaries. The output files begin with tuning/EUR."},
    {"make_sumstats_subset", "Create LD-aware summary splits.",
     "--blockdir summary/AFR/blocks --workdir subsets --bfile data/1000G_sample/chr "
     "--ld.ids data/1000G_sample/AFR_IDs.txt --sumstats summary/inputs/AFR/chr "
     "--by.chr.sumstats .tsv.gz --qc.snplist data/qc_snplist.txt --N.pop 20000 "
     "--prop.train 0.6 --prop.test 0.3 --n.folds 5 --seed 610041 "
     "--sumstats.snpID ID --sumstats.betaID BETA --sumstats.P P "
     "--sumstats.allele1ID A1 --sumstats.allele0ID REF",
     "First run the call summary example. Use the target LD blocks and\n"
     "normalized GWAS files. The new fold directories appear under subsets."},
    {"all_snp_weights", "Calculate candidate weights for one fold.",
     "--stage1 summary/AFR/fold1/beta/AFR_beta "
     "--stage2 summary/AFR/fold1/beta/prior_EUR --blockdir summary/AFR/blocks "
     "--fold 1 --workdir summary/AFR --bfile data/1000G_sample/chr "
     "--ld.ids data/1000G_sample/AFR_IDs.txt --strand.check 1",
     "Use a disposable copy of the call summary example. This rebuilds\n"
     "files in summary/AFR/fold1/prs_sumstats. Existing outputs can change."},
    {"pool_snp_scores", "Pool weights and scores across folds.",
     "--workdir summary/AFR --N.pop 20000 --prop.train 0.6 --prop.test 0.3 --n.folds 5",
     "Use a disposable copy of the call summary example. This rewrites\n"
     "pooled results under summary/AFR. Match the original fold settings."},
    {"summary", "Run the summary-only workflow.",
     summary_example, summary_details}
};

inline bool requested(string_view arg) {
    return arg == "--help" || arg == "-h";
}

inline void example(const string& text) {
    // Keep each flag with its value. Continuations work in a POSIX shell
    // or PowerShell, including when the example is pasted across lines.
    size_t start = 0, column = 0;
    while (start < text.size()) {
        auto end = text.find(" --", start);
        // A long multi-value flag (such as --score) can span two lines.
        const auto stop = end == string::npos ? text.size() : end;
        if (stop - start > 73) {
            auto space = text.rfind(' ', start + 73);
            if (space != string::npos && space > start) end = space;
        }
        const auto field = text.substr(start, end - start);
        if (column && column + field.size() + 1 > 77) {
            cout << ' ' << continuation << "\n    ";
            column = 4;
        } else if (column) {
            cout << ' ';
            ++column;
        }
        cout << field;
        column += field.size();
        if (end == string::npos) break;
        start = end + 1;
    }
    cout << '\n';
}

inline void tutorial(bool help) {
    if (help) {
        cout << "Start " << prefix << "tutorial in the folder containing data/.\n\n"
             << "Step 1: Choose Study Populations\n"
             << "Press Enter for AFR target and EUR base. Choose 2 to select AFR, EUR or EAS\n"
             << "as target with one or two bases. Choose 3 for a target alone.\n"
             << "View the base (1) or target (2) config, or press Enter to continue.\n"
             << "\nStep 2: Tuning the Base Population(s)\n"
             << "Choose individual records (Enter), summary statistics or automatic selection.\n"
             << "\nStep 3: Scoring the Target Population\n"
             << "Choose RR, CS or direct port. Choose RR for individual-level target tuning.\n"
             << "Effect correlations require a base. CS always uses GWAS summaries and LD.\n"
             << "Press Enter to run each command or q to quit. Existing runs are kept.\n\n"
             << "Fit the base, then choose one of the following target commands.\n"
             << prefix << "pipeline base data/eur.config --tuneData indiv --out tests/out/base\n"
             << prefix << "pipeline target data/afr.config --model tests/out/base/base-model.config"
             << " --tuneData sumstats --estimator rr --out tests/out/results\n\n"
             << "Joint estimation uses the saved European GWAS and the African GWAS.\n"
             << prefix << "pipeline target data/afr.config --model tests/out/base/base-model.config"
             << " --estimator cs --crossCorrs --out tests/out/results\n\n"
             << "Direct port applies the saved weights for each base separately.\n"
             << prefix << "pipeline target data/afr.config --model tests/out/base/base-model.config"
             << " --port --out tests/out/results\n\n"
             << website << '\n';
        return;
    }
    cout << tutorial_scene << '\n'
         << "Welcome to BridgePRS-2 Tutorial (press q to quit at any prompt)\n";
}
inline void home(bool extended) {
    cout << welcome << '\n'
         << "For more information, see our website at www.bridgePRS.net or type\n"
         << prefix << "tutorial, otherwise please run one of the following commands:\n\n"
         << "  1. " << prefix << "pipeline   (Choose and run a full pipeline)\n"
         << "  2. " << prefix << "gui        (Set up and run an analysis or save configs)\n"
         << "  3. " << prefix << "tools      (Create configs, check inputs, regenerate a report)\n"
         << "  4. " << prefix << "call       (Run subroutines for debugging and testing)\n";
    if (extended)
        cout << "Use " << prefix << "--version to print the software version.\n";
}

inline void csHelp(string_view action) {
    const string cmd=string(prefix)+"pipeline "+string(action);
    cout << "BridgePRS 2  /  continuous shrinkage (CS)\n\n"
         << "Use GWAS summaries with standard errors and a matched LD panel for each study.\n"
         << "CS shares SNP-specific shrinkage across studies. Add --crossCorrs to estimate\n"
         << "effect correlations on each chromosome.\n\n"
         << "One target GWAS\n";
    example(cmd+" --config_files data/afr.config --estimator cs -o single-cs");
    if (action=="target") {
        cout << "\nCS uses the saved discovery GWAS and its LD panel.\n";
        example(cmd+" data/afr.config --model base-model/base-model.config --estimator cs --crossCorrs -o cross-cs");
    } else {
        cout << "\nWith one to three independent bases, give the target first.\n";
        example(cmd+" --config_files data/afr.config data/eur.config --estimator cs --crossCorrs -o cross-cs");
        cout << "Add --baseTuneData auto to prepare reusable RR priors as well.\n";
    }
    cout << "\nDefaults: --iterations 2000  --burn-in 1000  --thin 5  --scale-prior bounded\n"
         << "See chromosome_correlations.tsv for the correlation settings and estimates.\n"
         << "With validation data, read validation/scores.dat.\n\n" << website << '\n';
}

inline void options(string_view) {
    cout << "\n  --tuneData auto           Infer tuning per study, or choose indiv or sumstats\n"
         << "  --baseTuneData            Override base tuning in go/full\n"
         << "  --targetTuneData          Override target tuning in go/full\n"
         << "  --estimator rr            Bayesian ridge regression (default)\n"
         << "  --estimator cs            Continuous shrinkage, summary target only\n"
         << "  --crossCorrs              Estimate effect correlations with bases\n"
         << "  --tuneData indiv,sumstats Compare both RR tuning choices\n"
         << "  --port                    Score with unchanged base weights\n"
         << "  --empty-fold stop         Require a model in every summary fold\n"
         << "\n  --phenotype y    --binary 0    --seed 20261218    --cores 2\n"
         << "See README.md or type " << prefix << "pipeline go --estimator cs --help\n";
}

inline void stageGuide(const Command& e, string_view stage, bool extended) {
    const string cmd = string(prefix) + "pipeline " + string(stage);
    cout << "BridgePRS 2  /  pipeline " << stage << "\n" << e.details << "\n\n"
         << stageUsage(stage) << "\n"
         << "  -o DIR            New or empty output directory\n";
    cout << "  --tuneData        auto (default), indiv or sumstats\n";
    if(stage!="base"&&stage!="build-model")
        cout << "  Default folder    tests/out, then tests/out-1, tests/out-2, ...\n"
             << "  PDF report        BridgePRS-2_run.pdf in the run folder\n";
    if(stage=="go"||stage=="full")
        cout << "  --baseTuneData    Override --tuneData for all raw bases\n"
             << "  --targetTuneData  Override --tuneData for the target\n";
    if(stage=="base")
        cout << "  A saved base supports RR and CS. Retain GWAS SE and LD for CS.\n";
    else
        cout << "  --estimator rr    Bayesian ridge regression (default)\n"
             << "  --estimator cs    Continuous shrinkage using GWAS summaries and LD\n"
             << "  --crossCorrs      Estimate cross-population effect correlations with bases\n"
             << "  --port            Apply saved base weights to target genotypes\n"
             << "  CS shares SNP-specific shrinkage across studies.\n"
             << "  Choose RR for individual-level target tuning.\n";
    cout << "  --phenotype y    --binary 0 (1 for cases and controls)    --cores 2\n"
         << "\nExample with the tutorial data\n";
    example(cmd + " " + e.example);
    if (stage == "base") {
        cout << "\nKeep base-model/ intact. Use the saved file with the AFR target\n";
        example(string(prefix) + "pipeline target " + saved_example);
        cout << "\nTwo bases using your own configs\n";
        example(cmd + " --config_files EUR.config EAS.config -o two-bases");
    } else if (stage == "target") {
        cout << "Read the prs column in\nsingle-fit/prs-single_AFR/quantify/AFR_quantify_preds.dat\n"
             << "\nWith the saved model from the pipeline base example\n";
        example(cmd + " " + saved_example);
        cout << "Saved folds carry their seed and fold count.\n";
    } else {
        cout << "\nRead the Weighted column in\n"
             << "fit/prs-combined_AFR-EUR/AFR_weighted_combined_preds.dat\n"
             << "With one config, go and target both fit a single population.\n";
        cout << "\nMixed example with summary tuning for EUR and individual tuning for AFR\n";
        example(cmd + " " + split_example);
        cout << "Both runs write base-model.config in their output directory.\n";
    }
    if (extended) {
        cout << "\n  --tuneData indiv,sumstats Compare both RR tuning choices\n";
        if(stage=="base"||stage=="go"||stage=="full")
            cout << "  Summary bases save five paired 60/40 priors for summary targets\n  and a full GWAS refit for individual targets.\n"
                 << "  --prepare-port            Also tune separate portable weights for a summary base\n";
        if(stage!="base")cout << "  --base-ld POP=DIR         Relocate a saved LD panel\n";
        if(stage=="go"||stage=="full")cout << "  For CS, set --baseTuneData to also build reusable RR priors.\n";
        cout << "  --seed 20261218    --folds 5    --fst 0.1\n"
             << "See README.md for more options.\n";
        if(stage!="base")cout << "CS options      " << cmd << " --estimator cs --help\n";
    }
    else cout << "\nMore options     " << cmd << " --help\n";
    cout << website << '\n';
}

template<size_t N>
inline bool module(string_view group, const char* scene, const Command (&entries)[N],
                   int argc, char** argv) {
    if (argc == 2 || requested(argv[2])) {
        cout << scene << '\n' << "  " << prefix << group << " COMMAND [options]\n\n";
        if(group=="call")cout<<"Run individual subroutines for debugging and testing.\n\n";
        size_t width = 0;
        for (auto& e : entries) width = std::max(width, std::strlen(e.name));
        for (const auto& e : entries) {
            if (e.extendedOnly && argc==2) continue;
            cout << "  " << std::left << std::setw(int(width)+3) << e.name << e.description << '\n';
        }
        if (group=="tools" && argc==2)
            cout << "\nFor all tools, type " << prefix << "tools --help\n";
        cout << (group == "pipeline" ? "\nType a stage for examples.\n" : "\n")
             << "Each command takes --help. Try " << prefix << group << ' '
             << entries[0].name << " --help\n" << website << '\n';
        if (argc > 2 && group == "pipeline") options("go");
        return true;
    }
    string_view action = argv[2];
    if (group == "pipeline" && action == "full") action = "go";
    if (group == "pipeline" && action == "build-model") action = "base";
    if (group == "pipeline" && (action == "go" || action == "base" || action == "target")) {
        bool cs = false, help = false;
        for (int i=3; i<argc; ++i) {
            help |= requested(argv[i]);
            if (i+1<argc && string_view(argv[i])=="--estimator" && string_view(argv[i+1])=="cs") cs=true;
        }
        const string_view stage = action == "base" ? "base" : argv[2];
        if (cs && help && action!="base") {
            csHelp(stage);
            return true;
        }
        if (argc == 3 || help) {
            for (const auto& entry : pipelines) {
                if (action != entry.name) continue;
                stageGuide(entry, stage, help);
                return true;
            }
        }
    }
    if (!(group=="tools" && action=="plot" && argc==3) &&
        (argc != 4 || !requested(argv[3]))) return false;
    if (group == "call") {
        if (action == "est_beta_bychr") action = "est_beta";
        if (action == "est_beta_InformPrior_bychr") action = "est_beta_inform";
        if (action == "predict_bychr") action = "predict";
        if (action == "sumstats_only") action = "summary";
    } else if (action == "check") action = "check-data";
    for (auto& e : entries) {
        if (action != e.name) continue;
        const string cmd = string(prefix) + string(group) + " " + argv[2];
        cout << "BridgePRS 2  /  " << group << "  /  " << e.name << "\n\n"
             << e.description << '\n' << e.details << "\n\nExample\n";
        example(*e.example ? cmd + " " + e.example : cmd);
        if (action == "setup") {
            cout << "\nExample using your own population directories\n";
            example(cmd + " --targetDir study/pop_AFR --baseDir study/pop_EUR -o plan");
        }
        cout << "\n" << website << '\n';
        return true;
    }
    return false;
}

inline bool show(int argc, char** argv) {
    if (argc == 1 || requested(argv[1])) {
        home(argc > 1);
        return true;
    }
    const string_view group = argv[1];
    if (group == "tutorial" && argc == 3 && requested(argv[2])) {
        tutorial(true);
        return true;
    }
    if (group == "pipeline") {
        if (argc == 4 && requested(argv[3])) {
            const string_view action = argv[2];
            if (action == "setup") return module("tools", tools_scene, tools, argc, argv);
            if (action == "summary") return module("call", call_scene, calls, argc, argv);
            if (action == "single" || action == "prior" || action == "port") {
                const string stage = action == "single" ? "target" : "go";
                const string cmd = string(prefix) + "pipeline " + stage;
                cout << "See " << cmd << " --help\n";
                example(cmd + (action == "port" ? " --port " : " ") +
                        (action == "single" ? pipelines[2].example : pipelines[0].example));
                return true;
            }
        }
        return module(group, pipeline_scene, pipelines, argc, argv);
    }
    if (group == "call") return module(group, call_scene, calls, argc, argv);
    if (group == "tools") return module(group, tools_scene, tools, argc, argv);
    return false;
}
}  // namespace cli_help
