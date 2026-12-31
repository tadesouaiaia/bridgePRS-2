void preflight(const vector<Choice>&choices,const SS&files,bool build,string filter,bool write,bool explicitBinary,bool legacy,bool jointFit=false){
 // CS has its own shared-marker contract. Sequential stages instead
 // discover chromosomes separately and only intersect at transfer.
 const bool independent=!jointFit;
 // Preserve each raw discovery mask in its own metadata. The CS fit still
 // uses the intersection, including any saved bases read before this call.
 string sharedMask=mask;
 auto reset=[&]{mask.assign(22,'1');};
 auto remember=[&](const Pop&p){
  if(!independent)sharedMask=overlapMask(sharedMask,mask);
  check(mask.find('1')!=string::npos,"No usable autosomes for "+p.pop);
  populationMasks[p.pop]=mask;
  note("POPULATION="+p.pop+"  CHROMOSOME_MASK="+mask);
 };
 set<string> types,scales;
 bool needGWAS=build,fitBase=false,fitTarget=false;
 SS methodsUsed;
 for(auto&c:choices){
  string pair=c.base=="none"?"":"Base: "+c.base;
  if(c.target!="none")pair+=(pair.empty()?string():"  ")+string("Target: ")+c.target;
  if(find(methodsUsed.begin(),methodsUsed.end(),pair)==methodsUsed.end())methodsUsed.push_back(pair);
  note("PLAN  BASE_METHOD="+c.base+"  TARGET_METHOD="+c.target);
  fitBase|=c.base=="individual";fitTarget|=c.target=="individual";needGWAS|=c.target!="port";
 }
 ui.row("Tuning",methodsUsed);
 set<string> studyIDs;
 auto outcome=[&](Pop&p,string role,bool fit,bool validate){
  set<string> local;set<string> tuning;
  SS records;
  if(fit||validate||(role=="TARGET"&&!needGWAS))records.push_back(ui.path(p.file("GENOTYPE_PREFIX"))+"{chr}");
  for(string key:{"PHENOTYPE_FILE","VALIDATION_FILE"}){
   bool train=key=="PHENOTYPE_FILE";
   if(!(train?fit:validate)||p.get(key).empty())continue;
   string path=p.file(key);Table t(path);int id=t.col("IID"),y=t.col(pheno);set<string> ids;
   bool bin=true;size_t cases=0;double lo=INFINITY,hi=-INFINITY;
   for(auto&r:t.rows){
    check(studyIDs.count(r.at(id)),"Phenotype IID absent from genotype panel in "+path);
    check(ids.insert(r.at(id)).second,"Duplicate IID in "+path);
    check(train||!tuning.count(r.at(id)),"Tuning and validation IIDs overlap in "+role);
    double z=num(r.at(y));check(isfinite(z),"Invalid "+pheno+" in "+path);
    bin&=z==0||z==1;cases+=z==1;lo=min(lo,z);hi=max(hi,z);
   }
   check(hi>lo,"Constant or empty outcome in "+path);
   if(train)tuning=ids;
   if(bin&&allowQuantitative01){
    note("WARNING Treating 0/1 subset as quantitative at user request in "+path);
    bin=false;
   }
   string type=bin?"binary":"quantitative";local.insert(type);types.insert(type);
   records.push_back(string(train?"Tune: ":"Validate: ")+ui.path(path)+" (n="+to_string(ids.size())+(bin?", "+to_string(cases)+" cases":"")+")");
   note("  "+role+" "+(train?"TUNING":"VALIDATION")+"="+path+"  COLUMN="+pheno+"  TYPE="+type+"  N="+to_string(ids.size())+(bin?"  CASES="+to_string(cases):""));
  }
  ui.row("Genotypes",records);
  note(role+"  PHENOTYPE="+(local.empty()?string("unknown (no outcome used)"):join(SS(local.begin(),local.end()),'/')));
 };
 auto inspect=[&](Pop&p,string role,string file){
  string out=write?root+"/inputs/"+p.pop+"/chr":"";
  ui.row((role=="TARGET"||role=="FILTER_TARGET")?"Target":"Base "+role.substr(4),{p.pop,"Config: "+ui.path(file),"SNPs: "+ui.path(p.qc)});
  auto mapping=readGWAS(p,role,out);
  if(!jointFit&&role.rfind("BASE",0)==0&&mapping.column("SE").empty())
   note("WARNING No SE in "+p.pop+". CS and calibrated RR require standard errors in the discovery GWAS.");
  if(jointFit) check(!mapping.column("SE").empty(),"BridgePRS-2 Joint requires a GWAS standard error (SE) for "+p.pop);
  if(rrCrossCorrs) check(!mapping.column("SE").empty(),"--crossCorrs requires GWAS standard errors (SE) for "+p.pop);
  bool logistic=mapping.scale.rfind("LINEAR",0)!=0;
  scales.insert(logistic?"LOGISTIC":"LINEAR");
  if(logistic){
   types.insert("binary");
   check(jointFit||p.get("TUNING_SUMSTATS_PREFIX").empty(),"Independent linear tuning summaries are incompatible with logistic GWAS");
  }
  if(write)normalized[file]=out;
  string panel;
  required(p.qc);required(p.ids);verifyPanel(p.ld,false,p.ids,p.qc,&panel);
  ui.row("LD-ref",{p.get("LDPOP",p.pop),ui.path(p.ld)+"{chr}",panel});
  note("  LD="+p.ld+"  IDS="+p.ids+"  SNP_FILE="+p.qc);
 };
 for(size_t i=0;i<files.size();i++){
  reset();
  bool base=build||i>0;string role=base?"BASE"+to_string(build?i+1:i):"TARGET";
  Pop p(files[i],!base&&!needGWAS);note(role+"  POP="+p.pop+"  CONFIG="+files[i]);
  note("  CONFIGURED GWAS="+string(p.ss.empty()?"no":"yes")+" GENOTYPES="+(p.get("GENOTYPE_PREFIX").empty()?"no":"yes")+" TUNING="+(p.get("PHENOTYPE_FILE").empty()?"no":"yes")+" VALIDATION="+(p.get("VALIDATION_FILE").empty()?"no":"yes"));
  if(base||needGWAS)inspect(p,role,files[i]);else {ui.row("Target Data",{p.pop,"Config: "+ui.path(files[i]),"Frozen transfer"});sampleIDs.clear();note("  GWAS=unused (frozen port)");}
  // CS uses discovery and LD coverage even if individual RR tuning has fewer chromosomes.
  if(base)discoveryMasks[p.pop]=mask;
  bool fit=base?any_of(choices.begin(),choices.end(),[&](const Choice& c){return baseChoice(c.base,p)=="individual";}):fitTarget,validate=!base&&!legacy&&!p.get("VALIDATION_FILE").empty();
  if(base&&fit)check(!p.get("PHENOTYPE_FILE").empty()&&!p.get("GENOTYPE_PREFIX").empty(),
   "Individual base tuning needs GENOTYPE_PREFIX and TUNING_PHENOTYPES for "+p.pop);
  if(fit||validate||(!base&&!needGWAS)){
   const auto discovery=mask;
   studyIDs=verifyPanel(p.file("GENOTYPE_PREFIX"),true);
   note("  GENOTYPES="+p.file("GENOTYPE_PREFIX"));
   // A validation-only panel may cover fewer chromosomes. This must affect
   // scoring, never which summary statistics are split or which models win.
   if(jointFit&&base)mask=discovery;
   if(!base&&needGWAS&&!fit&&validate){
    validationMask=mask;
    note("VALIDATION_CHROMOSOME_MASK="+validationMask);
    mask=discovery;
   }
  }
  if(!jointFit&&base&&!p.get("TUNING_SUMSTATS_PREFIX").empty())for(auto&c:choices)
   if(baseChoice(c.base,p)=="sumstats")for(int j=1;j<=22;j++){
    if(mask[j-1]=='0')continue;
    string path=p.file("TUNING_SUMSTATS_PREFIX")+to_string(j)+p.get("TUNING_SUMSTATS_SUFFIX",".tsv.gz");
    required(path);InputLine in(path);string h;check(in.next(h),"Missing tuning summary header "+path);
    auto cols=tokens(h,h.find(',')!=string::npos?',':0);
    for(string k:{"ID","A1","REF","BETA","X_VAR","Y_VAR","OBS_CT"})check(find(cols.begin(),cols.end(),k)!=cols.end(),"Missing "+k+" in "+path);
   }
  if(!base&&validate&&!quick&&studyIDs.empty())throw runtime_error("No genotype samples available");
  outcome(p,role,fit,validate);
  remember(p);
 }
 if(!filter.empty()){reset();Pop p(filter);inspect(p,"FILTER_TARGET",filter);}
 set<string> seen;
 for(auto&choice:choices)for(auto&file:choice.models)if(seen.insert(file).second){
  reset();
  string d=modelDir(file);Pop b(file);
  string savedMask=b.get("MODEL_CHROMOSOMES",string(22,'1'));check(savedMask.size()==22&&savedMask.find_first_not_of("01")==string::npos,"Invalid saved chromosome mask");
  for(int j=1;j<=22;j++)if(savedMask[j-1]=='0')excludeChr(j,"unavailable in saved base "+b.pop);
  remember(b);
  if(needGWAS)scales.insert(b.get("MODEL_EFFECT","LINEAR"));
  if(rrCrossCorrs){
   check(fs::is_directory(fs::path(b.get("MODEL_LD")).parent_path()),"Missing LD reference for "+b.pop+". Supply --base-ld "+b.pop+"=DIR.");
   required(b.get("MODEL_IDS"));required(b.get("MODEL_QC"));
   for(int j=1;j<=22;j++)if(mask[j-1]!='0')
    for(string ext:{".bed",".bim",".fam"})required(b.get("MODEL_LD")+to_string(j)+ext);
  }
  bool individual=b.get("MODEL_METHOD")=="Individual";
  string type=individual?(b.get("MODEL_BINARY")=="1"?"binary":"quantitative"):"unknown (summary model)";
  if(individual&&needGWAS)types.insert(type);
  for(auto&c:choices)if(find(c.models.begin(),c.models.end(),file)!=c.models.end()){
   string base=d+"/build-model_"+b.pop;
   if(c.target=="port"){
    string weights=base+(b.get("MODEL_PORT")=="separate"?"/port/weights.dat":"/weights.dat");
    check(b.get("MODEL_PORT")!="empty"&&fs::is_regular_file(weights)&&fs::file_size(weights)>0&&!Table(weights).rows.empty(),
          "No portable weights for "+b.pop+". Restore "+weights+" or rebuild with pipeline base --tuneData sumstats --prepare-port.");
    continue;
   }
   bool fold=c.target=="sumstats"&&baseChoice(c.base,b)=="sumstats"&&!fixedSummary(b);
   if(!fold&&b.get("MODEL_NO_LOCI")=="1"){
    check(lines(base+"/empty_prior.txt")==SS{"NO_LOCI"},"Missing empty model marker in "+base);
    continue;
   }
   for(int f=1;f<=(fold?stoi(b.get("MODEL_FOLDS")):1);f++){
    string path=fold?d+"/"+b.pop+"/fold"+to_string(f):base;
    if(fold&&b.emptyBaseFold(f)){
     check(emptyFold=="skip","Saved base "+b.pop+" has no loci in fold "+to_string(f)+". Use --empty-fold skip.");
     const string marker=path+"/prs_sumstats/empty_fold.txt";
     required(marker);
     check(lines(marker)==SS{"NO_LOCI"}&&!fs::exists(path+"/prs_sumstats/best_model_params.dat"),"Inconsistent saved base fold "+path);
     continue;
    }
    if(rrCrossCorrs)for(int i=1;i<=22;i++)if(mask[i-1]!='0'){
     string chr=to_string(i);
     string data=fold?path+"/sumstat_subset/chr"+chr+".dat.gz":b.file("SOURCE")+chr+b.suffix;
     required(data);
     InputLine reader(data);string header;
     check(reader.next(header),"Missing saved GWAS header in "+data);
     auto cols=fields(header);
     check(find(cols.begin(),cols.end(),"SE")!=cols.end(),"--crossCorrs requires SE in "+data);
    }
    required(fold?path+"/prs_sumstats/best_model_params.dat":path+"/predict/"+b.pop+"_predict_best_model_params.dat");
    check(fs::is_directory(path+"/prior/lambda")&&!fs::is_empty(path+"/prior/lambda"),"Missing prior matrices in "+path);
    for(int i=1;i<=22;i++)if(mask[i-1]!='0')required(path+"/prior/"+b.pop+"_prior_beta_bar_chr"+to_string(i)+".txt.gz");
   }
  }
  ui.row("Saved base",{b.pop,"Model: "+ui.path(d)});
  note("SAVED_BASE="+b.pop+"  MODEL="+d+"  PHENOTYPE="+type+"  TRAIT="+b.get("MODEL_TRAIT"));
 }
 check(scales.size()<=1,"GWAS scale mismatch. Use all linear or all logistic/OR discovery files");
 if(!scales.empty())modelEffect=*scales.begin();
 check(types.size()<=1,"Phenotype type mismatch across active populations or tuning/validation files. Check the selected phenotype column.");
 if(!types.empty()){
  string code=*types.begin()=="binary"?"1":"0";
  check(!explicitBinary||code==binary,"--binary disagrees with observed coding of "+pheno);
  binary=code;
 }
 mask=independent?populationMasks.at(Pop(files.front(),true).pop):sharedMask;
 applyMask();
 note("RESOLVED_BINARY="+binary+"  PHENOTYPE_COLUMN="+pheno+(types.empty()?"  (no observed type)":""));

}
