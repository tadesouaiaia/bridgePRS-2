// Included inside the pipeline's private namespace.
// Keep internal method names in model metadata and output paths.
string tuningFlag(const string& value){return value=="individual"?"indiv":value;}
string tuningList(SS values){
 for(auto& value:values)value=tuningFlag(value);
 return join(values);
}
struct Choice{string base,target;SS models;size_t portIndex=0;string pop;};
string availableBase(const Pop&b){
 if(!b.get("MODEL_METHOD").empty())return b.get("MODEL_METHOD")=="Individual"?"individual":"sumstats";
 if(!b.get("TUNING_MODE").empty())return b.get("TUNING_MODE")=="individual"?"individual":"sumstats";
 return (b.get("PHENOTYPE_FILE").empty()||b.get("GENOTYPE_PREFIX").empty())?"sumstats":"individual";
}
string baseChoice(const string& mode,const Pop& p){return mode=="mixed"?availableBase(p):mode;}
string inferBases(const vector<Pop>& inputs){
 set<string> modes;
 for(const auto& p:inputs)modes.insert(availableBase(p));
 return modes.size()==1?*modes.begin():"mixed";
}
vector<Choice> plan(const string&op,const SS&files,const BaseModels&saved,SS bs,SS ts,int nf,unsigned seed){
 bool build=op=="base",single=op=="single",legacy=op=="summary";
 size_t nb=build?files.size():files.size()+saved.size()-1;
 if(op=="port"){check(ts[0]=="auto"||ts==SS{"port"},"port conflicts with target methods");ts={"port"};}
 if(legacy){check(bs[0]!="individual"&&ts[0]!="individual"&&bs.size()==1&&ts.size()==1&&ts[0]!="port","summary only supports sumstats");bs={"sumstats"};ts={"sumstats"};}
 if(single)check(find(ts.begin(),ts.end(),"port")==ts.end(),"Port requires a base. Single-population analysis accepts indiv or sumstats.");
 Pop t(files.front(),true);
 if(build)ts={"none"};
 else if(ts[0]=="auto"){
  if(t.ss.empty()&&op!="prior"&&!single)ts={"port"};
  else if(!saved.empty()&&saved.bases.front().configs.size()==1&&saved.bases.front().configs.count("folds"))
   ts={"sumstats"};
  else ts={t.get("PHENOTYPE_FILE").empty()||t.get("GENOTYPE_PREFIX").empty()?"sumstats":"individual"};
 }
 if(single)bs={"none"};
 vector<Choice> result;
 for(string b:bs){
  if(b=="auto"&&!saved.empty()){
   size_t indiv=count_if(saved.bases.begin(),saved.bases.end(),[](auto& v){return v.configs.count("individual")||v.configs.count("individual_port");});
   b=indiv==saved.size()?"individual":indiv?"mixed":"sumstats";
  }
  vector<Pop> inputs;
  if(!single&&saved.empty()){
   for(size_t i=build?0:1;i<files.size();i++)inputs.emplace_back(files[i]);
   if(b=="auto")b=inferBases(inputs);
  }
  set<string> names;
  if(!build)names.insert(t.pop);
  for(auto&p:inputs)check(names.insert(p.pop).second,"Duplicate population "+p.pop);
  for(auto&base:saved.bases)check(names.insert(base.pop).second,"Duplicate population "+base.pop);
  for(string m:ts){
   SS resolved=saved.select(b,m);
   if(!saved.empty()){
    inputs.clear();
    for(auto&file:resolved)inputs.emplace_back(file);
   }
   check(m!="port"||(!single&&op!="prior"),"Port requires a base and cannot be combined with prior");
   if(!build){
    if(m!="port")check(!t.ss.empty(),"Target GWAS required for "+m);
    if(m=="individual")check(!t.get("PHENOTYPE_FILE").empty(),"Individual target tuning requires TUNING_PHENOTYPES");
    if(m!="sumstats"||(!legacy&&!t.get("VALIDATION_FILE").empty()))check(!t.get("GENOTYPE_PREFIX").empty(),"Target GENOTYPE_PREFIX required for scoring");
   }

   for(auto&p:inputs){
    if(!saved.empty()){

     bool folds=m=="sumstats"&&baseChoice(b,p)=="sumstats"&&!fixedSummary(p);
     if(folds)check(p.get("MODEL_FOLDS")==to_string(nf)&&p.get("MODEL_SEED")==to_string(seed),"Saved summary folds must match --folds and --seed");
     else check(baseChoice(b,p)==availableBase(p),"Saved model lacks "+b+" weights. Supply a matching base-model.config file.");
    }else{
     check(!p.ss.empty(),"Base GWAS missing");
     if(baseChoice(b,p)=="individual")check(!p.get("PHENOTYPE_FILE").empty()&&!p.get("GENOTYPE_PREFIX").empty(),"Base individual requires PHENOTYPE_FILE and GENOTYPE_PREFIX");
    }
   }
   if(nb>1&&m=="port"){
    for(size_t j=0;j<nb;j++)result.push_back({b,m,saved.empty()?SS{}:SS{resolved[j]},j+1,inputs[j].pop});
   }else result.push_back({b,m,resolved});
  }
 }
 return result;
}
void comparison(const string&op,const vector<Choice>&choices,int n,char**argv,const SS&files,const BaseModels&saved){
 BaseModels collected;
 bool build=op=="base";
 string out=root+(build?"/methods.tsv":"/comparison.tsv");
 ofstream table(out);check(bool(table),"Cannot write "+out);
 table<<"base_method\ttarget_method\tfolder\tstatus\tN\tPearson_r\tlinear_adjusted_R2\tscores"<<(binary=="1"?"\t"+binaryHeader:"")<<"\n";
 string missing=binary=="1"?"\tNA\tNA\tNA\tNA":"";
 map<string,double> reference;map<string,vector<double>> paired;SS labels;
 ui.stage("Compare tuning methods");
 for(auto&c:choices){
  string name=c.base=="none"?"single":"base-"+c.base;
  if(!build)name+="_target-"+c.target;
  if(c.portIndex)name+="-"+c.pop;
  string d=root+"/"+name;
  SS args=SS{executable,"pipeline",op=="single"?"target":op,"--config_files"}+(c.portIndex&&c.models.empty()?SS{files.front(),files.at(c.portIndex)}:files);
  if(!c.models.empty()){
   BaseModels selected;
   for(auto&b:saved.bases)if(!c.portIndex||b.pop==c.pop)selected.bases.push_back(b);
   string modelFile=d+".config";
   selected.write(modelFile);
   args=args+SS{"--model",modelFile};
  }
  const bool rawBases=!build&&c.models.empty()&&op=="go";
  if((build||rawBases)&&c.base!="mixed"&&c.base!="none")
   args=args+SS{build?"--tuneData":"--baseTuneData",tuningFlag(c.base)};
  if(c.target=="port")args.push_back("--port");
  else if(!build)args=args+SS{rawBases?"--targetTuneData":"--tuneData",tuningFlag(c.target)};
  args=args+SS{"-o",d,"--binary",binary};
  for(int i=1;i<n;i++){
   string k=argv[i];
   if(k=="--prepare-port"&&c.base!="sumstats")continue;
   if(i==1&&!k.empty()&&k[0]!='-')continue; // positional config is already in files
   if(k=="--config-files"||k=="--config_files"||k=="--model"||k=="--models"){while(i+1<n&&argv[i+1][0]!='-')i++;continue;}
   if(k=="--port")continue;
   if(k=="--baseTuneData"||k=="--targetTuneData"||k=="--tuneData"||
      k=="--binary"||k=="-o"||k=="--out"){i++;continue;}
   args.push_back(k);
  }
  report<<"RUN="<<name<<" BASE_METHOD="<<c.base<<" TARGET_METHOD="<<c.target<<endl;
  auto started=chrono::steady_clock::now();
  ui.task(name);
  bool ok=host::launch(args,root+"/logs/steps.log");
  trace<<name<<"\t"<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<"\t"<<join(args,' ')<<endl;
  table<<c.base<<"\t"<<c.target<<"\t"<<name<<"\t";
  if(!ok){table<<"failed\tNA\tNA\tNA\tNA"<<missing<<endl;throw runtime_error("Failed run "+name+" (see its logs)");}
  ui.complete();
  if(c.base!="none"&&saved.empty())collected.merge(BaseModels::load(d+"/base-model.config"));
  string path;
  if(!build)for(auto&e:fs::recursive_directory_iterator(d)){
   string f=e.path().filename().string(),dir=e.path().parent_path().filename().string();
   if((c.target=="port"&&f=="scores.dat")||(c.target=="sumstats"&&dir=="validation"&&f=="scores.dat")||
     (c.target=="individual"&&(c.base=="none"?f.find("_quantify_preds.dat")!=string::npos:f.find("_weighted_combined_preds.dat")!=string::npos))){
    check(path.empty(),"Multiple score tables");path=e.path().string();
   }
  }
  if(path.empty()&&!build&&c.target=="individual"&&!Pop(files.front(),true).get("VALIDATION_FILE").empty())throw runtime_error("Missing expected individual score table in "+name);
  if(path.empty()){table<<(build?"built":"unevaluated")<<"\tNA\tNA\tNA\tNA"<<missing<<endl;continue;}
  Table data(path);vector<double> y,x;map<string,double> current;int id=data.col("IID"),phen=data.col("pheno");
  for(auto&r:data.rows){
   double a=num(r.at(phen)),b=num(r.back());string iid=r.at(id);
   check(isfinite(a)&&isfinite(b)&&current.emplace(iid,a).second,"Invalid or duplicate evaluation row");
   y.push_back(a);x.push_back(b);paired[iid].push_back(b);
  }
  if(labels.empty())reference=current;
  if(current!=reference){table<<"cohort_mismatch\tNA\tNA\tNA\tNA"<<missing<<endl;throw runtime_error("Validation IDs or phenotypes differ in "+name);}
  labels.push_back(name);
  double cor=y.size()>2?cov(x,y)/sqrt(cov(x,x)*cov(y,y)):NAN;
  table<<"evaluated\t"<<y.size()<<"\t"<<(isfinite(cor)?fmt(cor):"NA")<<"\t"
       <<(isfinite(cor)?fmt(1-(1-cor*cor)*(y.size()-1.)/(y.size()-2.)):"NA")<<"\t"<<fs::relative(path,root).string();
  if(binary=="1")table<<"\t"<<BinaryStats(y,x).fields();
  table<<endl;
 }
 if(!labels.empty()){
  ofstream merged(root+"/paired_scores.tsv");check(bool(merged),"Cannot write paired scores");
  merged<<"IID\tpheno\t"<<join(labels,'\t')<<"\n";
  for(auto&[id,y]:reference){merged<<id<<"\t"<<fmt(y);for(auto x:paired.at(id))merged<<"\t"<<fmt(x);merged<<"\n";}
  merged.close();check(bool(merged),"Failed writing paired scores");
 }
 table.close();check(bool(table),"Cannot finish comparison table");
 collected.publish();
 ui.complete();ui.field("Results table",out);
}
