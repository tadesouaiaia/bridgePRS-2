// The dispatch record describes inputs actually used for target estimation.
// In particular, an individual base does not make a CS fit individually tuned.
void recordProcedure(const vector<Choice>& choices,const SS& files,const vector<Pop>& joint,
                     bool build,bool reuse,bool cs,bool zero,const StatisticalOptions& opts){
 auto label=[](string v){return v=="individual"?string("INDIV"):upper(v);};
 note("BASE_MODEL_REUSED="+string(reuse?"YES":"NO"));
 note("TUNING_REQUEST="+(opts.global.empty()?string("see stage selection"):opts.global));
 if(!build)note("TARGET="+Pop(files.front(),true).pop);
 for(auto&c:choices){
  auto port=c.target=="port";
  string estimator=build?"BASE":port?"PORT":cs?"CS":"RR";
  string strategy=build||port?"off":cs?(zero?"off":"per-chromosome"):(rrCrossCorrs?"auto":"off");
  note("ESTIMATOR="+estimator);
  note("CROSS_CORRELATIONS="+string(strategy=="off"?"OFF":"ON"));
  note("CORRELATION_STRATEGY="+strategy);
  note("TARGET_TUNING="+(cs?"SUMSTATS":port?"NONE":label(c.target)));
  if(cs)note("CS_INPUT=NORMALIZED_DISCOVERY_AND_LD  RR_PRIORS_USED=NO  INDIVIDUAL_TUNING_USED=NO");
  if(choices.size()==1)ui.field("Procedure",build?"Reusable base preparation":port?"Direct port":estimator+"    Effect correlations: "+strategy);
  size_t index=0;
  auto logBase=[&](const Pop& b){
   string key="BASE"+to_string(++index);
   string mode=cs&&reuse?(b.get("JOINT_INPUT_VERSION").empty()?availableBase(b):"GWAS-only"):baseChoice(c.base,b);
   note(key+"="+b.pop);note(key+"_TUNING="+label(mode));
   note(key+"_N="+b.N+"  LD="+b.get("MODEL_LD",b.ld)+"  SOURCE="+b.get("SOURCE",b.ss));
  };
  for(size_t j=build?0:1;j<files.size();j++)logBase(Pop(files[j]));
  for(auto&path:c.models)logBase(Pop(path));
  for(auto&b:joint)logBase(b);
  note("POPULATION_COUNT="+to_string(index+(!build)));
 }
}
