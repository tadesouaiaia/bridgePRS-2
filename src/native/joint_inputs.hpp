// Included inside the pipeline namespace. The reusable input to Joint is the
// normalized discovery GWAS. Posterior weights depend on the target and all bases.
void saveJointBase(const Pop& p,BaseModels&out,bool multi){
 const string tmp=root+"/joint-base.tmp";
 ofstream f(tmp);
 f<<"JOINT_INPUT_VERSION=1\nPOP="<<p.pop<<"\nSUMSTATS_SIZE="<<p.N
  <<"\nMODEL_EFFECT="<<modelEffect<<"\nMODEL_CHROMOSOMES="<<populationMasks.at(p.pop)
  <<"\nMODEL_LD="<<p.ld<<"\nMODEL_IDS="<<p.ids<<"\nMODEL_QC="<<p.qc
  <<"\nSOURCE=inputs/"<<p.pop<<"/chr\nSUMSTATS_SUFFIX=.tsv.gz\n";
 saveReference(f,p);
 f.close();
 check(bool(f),"Cannot write BridgePRS-2 Joint base metadata");
 string file=root+"/joint-base"+(multi?"-"+p.pop:"")+".config";
 fs::rename(tmp,file);
 out.add(p.pop,"joint",file);
}

// An intact Standard base can also supply the normalized GWAS and LD paths.
// Never read a base's fitted weights or transform its logistic input twice.
Pop readJointBase(const string& path){
 const string dir=modelDir(path);
 Pop p(path);
 const bool joint=!p.get("JOINT_INPUT_VERSION").empty();
 check(!joint||p.get("JOINT_INPUT_VERSION")=="1","Unsupported Joint base format in "+dir);
 check(!p.N.empty()&&num(p.N)>0&&isfinite(num(p.N))&&p.suffix==".tsv.gz",
       "Expected normalized base GWAS in "+dir+". Run pipeline base --tuneData sumstats.");
 const string active=p.get("MODEL_DISCOVERY_CHROMOSOMES",p.get("MODEL_CHROMOSOMES"));
 check(active.size()==22&&active.find_first_not_of("01")==string::npos,"Invalid base chromosome mask in "+dir);
 check(p.get("MODEL_EFFECT")=="LINEAR"||p.get("MODEL_EFFECT")=="LOGISTIC","Missing GWAS scale in "+dir);
 p.ss=p.file("SOURCE");p.ld=p.file("MODEL_LD");p.ids=p.file("MODEL_IDS");p.qc=p.file("MODEL_QC");
 check(fs::is_directory(fs::path(p.ld).parent_path()),"Missing LD panel for "+p.pop+". Supply --base-ld "+p.pop+"=DIR for the matching reference panel.");
 required(p.ids);required(p.qc);
 for(int c=1;c<=22;c++){
  if(active[c-1]=='0'){excludeChr(c,"unavailable in saved base "+p.pop);continue;}
  const string file=p.ss+to_string(c)+p.suffix;
  required(file);
  InputLine reader(file);string line;
  check(reader.next(line),"Missing normalized GWAS header in "+file);
  const auto cols=fields(line);
  for(string name:{"ID","A1","REF","BETA","SE"})
   check(find(cols.begin(),cols.end(),name)!=cols.end(),"Missing "+name+" in saved GWAS "+file);
 }
 sampleIDs.clear();
 verifyPanel(p.ld,false,p.ids,p.qc);
 note("JOINT_BASE="+p.pop+"  INPUT="+path);
 return p;
}

vector<Pop> jointInputs(const SS& files,const SS& models){
 set<string> names;
 auto inspect=[&](const Pop& p){
  check(!p.ss.empty(),"BridgePRS-2 Joint requires a discovery GWAS for "+p.pop);
  check(names.insert(p.pop).second,"Duplicate population "+p.pop);
 };
 for(auto& f:files)inspect(Pop(f));
 vector<Pop> saved;
 for(auto& dir:models){
  saved.push_back(readJointBase(dir));
  inspect(saved.back());
 }
 return saved;
}
