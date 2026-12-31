// Each public file indexes the complete set of fitted populations. A comparison
// can have a full model and a separate set of fold priors for the same base.
string modelDir(const string& config){return fs::path(config).parent_path().string();}

struct BaseModels {
 struct Base {string pop; map<string,string> configs;};
 vector<Base> bases;
 size_t size()const{return bases.size();}
 bool empty()const{return bases.empty();}

 void add(const string&pop,const string&kind,const string&path){
  auto it=find_if(bases.begin(),bases.end(),[&](auto&b){return b.pop==pop;});
  if(it==bases.end()){bases.push_back({pop,{}});it=prev(bases.end());}
  it->configs.emplace(kind,path);
 }
 void merge(const BaseModels&other){
  for(auto&b:other.bases)for(auto&[kind,path]:b.configs)add(b.pop,kind,path);
 }
 bool hasIndividual()const{
  for(auto&b:bases)if(!b.configs.count("individual")&&!b.configs.count("individual_port"))return false;
  return true;
 }
 SS select(const string&method,const string&target)const{
  SS paths;
  for(auto&b:bases){
   string kind=method=="mixed"?(b.configs.count("individual")?"individual":"sumstats"):method;
   const string selected=kind;
   if(method=="joint")kind=b.configs.count("joint")?"joint":b.configs.begin()->first;
   else if(target=="sumstats"&&selected=="sumstats"){
    if(!b.configs.count("sumstats")||!fixedSummary(Pop(b.configs.at("sumstats"))))kind="folds";
   }
   else if(target=="port"&&b.configs.count(selected+"_port"))kind+="_port";
   auto it=b.configs.find(kind);
   check(it!=b.configs.end(),"No saved "+kind+" model for "+b.pop+". Run pipeline base with the required tuning method.");
   paths.push_back(it->second);
  }
  return paths;
 }

 void write(const string&path)const{
  check(size()>=1&&size()<=3,"Expected one to three saved bases");
  ofstream out(path+".tmp");
  auto parent=fs::absolute(path).parent_path().lexically_normal();
  out<<"BRIDGEPRS_BASE_MODEL=3\nBASE_COUNT="<<size()<<"\n";
  for(size_t i=0;i<size();i++){
   auto&b=bases[i];string k="BASE_"+to_string(i+1)+"_";
   out<<"\n"<<k<<"POP="<<b.pop<<"\n";
   for(auto&[kind,file]:b.configs){
    check(fs::is_regular_file(file)&&fs::path(file).is_absolute()&&file.find_first_of("\r\n")==string::npos,"Invalid saved model path "+file);
    auto key=k+upper(kind);
    auto relative=fs::path(file).lexically_normal().lexically_relative(parent);
    check(!relative.empty(),"Keep saved bases on the same volume as the model index");
    out<<key<<"_CONFIG="<<relative.generic_string()<<"\n";
    string dir=relative.has_parent_path()?relative.parent_path().generic_string():".";
    if(kind=="joint")out<<key<<"_GWAS_DIR="<<dir<<"/inputs/"<<b.pop<<"\n";
    else if(kind=="folds")out<<key<<"_DIR="<<dir<<"/"<<b.pop<<"\n";
    else out<<key<<"_DIR="<<dir<<"/build-model_"<<b.pop<<"\n";
   }
  }
  out.close();check(bool(out),"Cannot write "+path);
  fs::rename(path+".tmp",path);
 }
 void publish()const{
  if(empty())return;
  string path=root+"/base-model.config";
  write(path);
  note("BASE_MODEL="+path);
 }
 static BaseModels load(const string&path){
  check(fs::is_regular_file(path),"Expected one saved base-model.config file after --model. Run pipeline base first.");
  map<string,string> fields;
  for(auto line:lines(path)){
   if(!line.empty()&&line.back()=='\r')line.pop_back();
   if(line.empty()||line[0]=='#')continue;
   auto eq=line.find('=');
   check(eq!=string::npos&&fields.emplace(line.substr(0,eq),line.substr(eq+1)).second,"Invalid or repeated field in "+path);
  }
  bool current=fields["BRIDGEPRS_BASE_MODEL"]=="3";
  bool relative=current||fields["BRIDGEPRS_BASE_MODEL"]=="2";
  auto resolve=[&](const string& name){
   fs::path f(name);
   check(relative==f.is_relative(),"Incorrect path format for saved model version in "+path);
   return (fs::absolute(path).parent_path()/f).lexically_normal().string();
  };
  check(relative||fields["BRIDGEPRS_BASE_MODEL"]=="1","Unsupported model version. Expected v1, v2 or v3 base-model.config from pipeline base or go. For raw base configs use pipeline go.");
  check(set<string>{"1","2","3"}.count(fields["BASE_COUNT"]),"Invalid BASE_COUNT in "+path);
  int count=stoi(fields["BASE_COUNT"]);
  fields.erase("BRIDGEPRS_BASE_MODEL");fields.erase("BASE_COUNT");
  BaseModels result;
  for(int i=1;i<=count;++i){
   string k="BASE_"+to_string(i)+"_",name=fields[k+"POP"];
   fields.erase(k+"POP");
   for(string kind:{"individual","sumstats","folds","joint","individual_port","sumstats_port"}){
    string key=k+upper(kind),entry=key+"_CONFIG";
    if(!fields.count(entry))continue;
    string file=resolve(fields.at(entry));
    fields.erase(entry);
    check(fs::path(file).is_absolute()&&fs::is_regular_file(file),"Missing absolute saved model path "+file);
    Pop meta(file);
    const bool paired=meta.get("MODEL_VERSION")=="3";
    check(paired?current:meta.get("MODEL_VERSION",meta.get("MODEL_ESTIMATOR").empty()?"2":"")=="2","Unsupported saved prior version in "+file);
    if(paired){
     check((kind=="sumstats"||kind=="folds")&&meta.get("MODEL_METHOD")=="SumstatsOnly"&&
           meta.get("MODEL_ESTIMATOR")=="FOLD60_AND_U60_FULL"&&refitMode(meta.get("MODEL_REFIT"))&&
           meta.get("MODEL_FOLD_VARIANCE")=="block"&&meta.get("MODEL_FOLD_REFIT")=="no"&&
           !meta.get("MODEL_PORT").empty()&&!meta.get("MODEL_SEED").empty()&&num(meta.get("MODEL_FOLDS","0"))>0,
           "Incomplete paired base metadata in "+file);
    }
    check(meta.pop==name,"Saved population mismatch for "+name+" in "+path);
    bool joint=kind=="joint",folds=kind=="folds";
    check(joint?meta.get("JOINT_INPUT_VERSION")=="1":!meta.get("MODEL_METHOD").empty(),"Invalid base metadata "+file);
    if(meta.get("MODEL_VERSION")=="2"&&meta.get("MODEL_METHOD")=="SumstatsOnly"){
     check(meta.get("MODEL_ESTIMATOR")=="U60_FULL"&&refitMode(meta.get("MODEL_REFIT"))&&
           !meta.get("MODEL_PORT").empty(),"Incomplete U60 model metadata in "+file);
    }
    if(!meta.get("MODEL_REFIT").empty()){
     check((kind=="sumstats"||paired) && refitMode(meta.get("MODEL_REFIT")) &&
           meta.get("MODEL_SELECTION_DRAWS")=="5" && (paired||meta.get("MODEL_FOLDS")=="0"),
           "Unsupported full-data prior in "+file);
     check(set<string>{"prior","separate","empty"}.count(meta.get("MODEL_PORT","prior")),
           "Invalid saved port mode in "+file);
    }
    if(folds)check(meta.get("MODEL_FOLDS","0")!="0","Missing saved folds in "+file);
    if(!folds&&!joint)check((meta.get("MODEL_METHOD")=="Individual")==(kind.find("individual")==0),"Inconsistent model method in "+file);
    string dir=key+(joint?"_GWAS_DIR":"_DIR");
    string expected=modelDir(file)+(joint?"/inputs/":folds?"/":"/build-model_")+name;
    check(resolve(fields[dir])==fs::path(expected).lexically_normal().string()&&fs::is_directory(expected),"Missing or inconsistent model directory "+expected);
    fields.erase(dir);
    result.add(name,kind,file);
   }
   check(result.size()==size_t(i),"Missing or duplicate population in "+path);
   const auto& cfg=result.bases.back().configs;
   for(const auto& entry:cfg)if(current&&Pop(entry.second).get("MODEL_VERSION")=="3")
    check(cfg.count("sumstats")&&cfg.count("folds")&&cfg.at("sumstats")==cfg.at("folds"),
          "Expected matching full and fold priors for "+name+" in "+path);
  }
  check(fields.empty(),"Unrecognized model fields in "+path);
  return result;
 }
};
