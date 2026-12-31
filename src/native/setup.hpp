void setupConfigs(int n,char**v){
 map<string,string> kv;string dest,data;
 for(int i=0;i<n;i++){
  string a=v[i];if(a=="--help"||a=="-h"){
   cout<<"bridgePRS-2 tools create-configs --data DATA_DIR -o DIR\n"
       <<"bridgePRS-2 tools make-config --pop POP [--sumstats-file FILE | --sumstats-prefix PREFIX [--sumstats-suffix SUFFIX]] [--sumstats-size N] [--ld-path DIR] [--snp-file FILE] [--genotype-prefix PREFIX] [--tuning-phenotypes FILE] [--validation-phenotypes FILE] -o POP.config\n";return;
  }
  check(i+1<n,"Missing argument for "+a);string val=v[++i];
  if(a=="--data"){data=fs::absolute(val).string();continue;}
  if(a=="-o"||a=="--out"){dest=val;continue;}
  check(a.rfind("--",0)==0,"Unknown setup argument "+a);
  string k=upper(a.substr(2));replace(k.begin(),k.end(),'-','_');
  check(set<string>{"POP","LDPOP","LD_PATH","SNP_FILE","GENOTYPE_PREFIX","TUNING_PHENOTYPES","VALIDATION_PHENOTYPES","SUMSTATS_FILE","SUMSTATS_PREFIX","SUMSTATS_SUFFIX","SUMSTATS_SIZE"}.count(k),"Unknown setup option "+a);
  if(k!="POP"&&k!="LDPOP"&&k!="SUMSTATS_SIZE"&&k!="SUMSTATS_SUFFIX")val=fs::absolute(val).lexically_normal().string();
  kv[k]=val;
 }
 check(!dest.empty(),"Specify -o destination. Use --help for setup options.");
 vector<map<string,string>> plans;
 if(!data.empty()){
  check(kv.empty(),"Use --data alone with -o DIR or set up one population with --pop");
  for(auto&e:fs::directory_iterator(data)){
   string name=e.path().filename().string();if(!e.is_directory()||name.rfind("pop_",0)!=0)continue;
   string pop=name.substr(4),d=e.path().string();
   map<string,string> a={{"POP",pop},{"LD_PATH",data+"/1000G_sample"},{"SNP_FILE",data+"/qc_snplist.txt"},{"SUMSTATS_PREFIX",d+"/sumstats/"+pop+".chr"}};
   if(fs::exists(d+"/genotypes/chr1.bed"))a["GENOTYPE_PREFIX"]=d+"/genotypes/chr";
   for(auto&[k,s]:map<string,string>{{"TUNING_PHENOTYPES","_test.dat"},{"VALIDATION_PHENOTYPES","_valid.dat"}}){
    string f=d+"/phenotypes/"+pop+s;if(fs::exists(f))a[k]=f;
   }
   plans.push_back(a);
  }
  check(!plans.empty(),"No pop_* folders found under "+data);
 }else plans.push_back(kv);
 vector<pair<string,string>> pending;
 for(auto&a:plans){
  string pop=a["POP"];check(!pop.empty()&&pop.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==string::npos,"Set --pop NAME");
  check(!a.count("SUMSTATS_FILE")||(!a.count("SUMSTATS_PREFIX")&&!a.count("SUMSTATS_SUFFIX")),"Choose one file or a chromosome prefix");
  string file=data.empty()&&fs::path(dest).extension()==".config"?dest:dest+"/"+pop+".config";
  check(!fs::exists(file),"Refusing to overwrite "+file);
  if(!a.count("LDPOP"))a["LDPOP"]=pop;
  string mappings;
  if(a.count("SUMSTATS_FILE")||a.count("SUMSTATS_PREFIX")){
   Pop p;p.pop=pop;p.cfg=a;p.ss=a.at(a.count("SUMSTATS_FILE")?"SUMSTATS_FILE":"SUMSTATS_PREFIX");p.suffix=p.get("SUMSTATS_SUFFIX");
   try{
    auto m=readGWAS(p,pop,"",true);
    if(a.count("SUMSTATS_PREFIX"))a["SUMSTATS_SUFFIX"]=p.suffix;
    for(auto&[key,index]:m.ix)mappings+="# SSF-"+key+"="+m.h[index]+"\n";
    if(!a.count("SUMSTATS_SIZE")&&m.ix.count("N")){
     string value;bool same=true;
     for(int j=1;j<=(a.count("SUMSTATS_FILE")?1:22)&&same;j++){
      auto input=a.count("SUMSTATS_FILE")?p.ss:p.ss+to_string(j)+p.suffix;
      if(!fs::exists(input)||!fs::file_size(input))continue;
      InputLine in(input);string line;
      do{check(in.next(line),"Missing header");}while(trim(line).empty()||line.rfind("##",0)==0);
      check(tokens(line,m.sep)==m.h,"Inconsistent headers");
      while(in.next(line))if(!line.empty()){
       auto r=tokens(line,m.sep);string v=r.at(m.ix.at("N"));if(value.empty())value=v;
       if(v!=value){same=false;break;}
      }
     }
     if(same&&!value.empty()&&num(value)>0)a["SUMSTATS_SIZE"]=value;
    }
   }catch(exception&e){cerr<<"Setup warning: "<<e.what()<<"\n";mappings="# Resolve before running: "+string(e.what())+"\n";}
  }
  ostringstream f;f<<"# BridgePRS population config. Paths resolve relative to this file.\n";
  auto put=[&](string k,string hint){if(a.count(k))f<<k<<"="<<a.at(k)<<"\n";else f<<"# "<<k<<"="<<hint<<"\n";};
  put("POP",pop);put("LDPOP",pop);put("LD_PATH","reference_panel");put("SNP_FILE","qc_snplist.txt");
  f<<"\n# Discovery GWAS. Use either a single file with CHR or a prefix and suffix.\n";
  if(!a.count("SUMSTATS_PREFIX"))put("SUMSTATS_FILE","study.tsv.gz");
  if(!a.count("SUMSTATS_FILE")){put("SUMSTATS_PREFIX","sumstats/chr");put("SUMSTATS_SUFFIX",".tsv.gz");}
  put("SUMSTATS_SIZE","REQUIRED_FOR_GWAS");
  f<<"# Summary bases save paired 60/40 priors and a separate full-GWAS refit.\n"
     "# Use --tuneData sumstats for a summary base even with tuning records.\n"
     "# Retain GWAS standard errors for CS or RR with --crossCorrs.\n"
     "# Logistic inputs need an effect scale, SE and discovery case/control counts.\n"
     "# EFFECT_TYPE=LOGOR\n# SE_SCALE=LOGOR\n# N_CASES=\n# N_CONTROLS=\n";
  f<<"\n# Optional study records. Use independent samples for tuning and validation.\n";
  put("GENOTYPE_PREFIX","genotypes/chr");put("TUNING_PHENOTYPES","tuning.tsv");put("VALIDATION_PHENOTYPES","validation.tsv");
  f<<"\n# Header overrides. Uncomment only those needed. Match exact header spelling.\n"<<(mappings.empty()?"# SSF-P=the_pvalue\n# SSF-SE=stderr\n":mappings);
  pending.push_back({file,f.str()});
 }
 for(auto&[file,body]:pending){
  fs::create_directories(fs::absolute(file).parent_path());ofstream f(file);f<<body;f.close();check(bool(f),"Cannot write "+file);cout<<"Created "<<file<<endl;
 }
}
