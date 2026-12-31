// Only setup may search population folders. Ordinary fits always receive config paths.
string oneCandidate(SS a,string role,bool required=false){
 sort(a.begin(),a.end());a.erase(unique(a.begin(),a.end()),a.end());
 check(a.size()<2,"Ambiguous "+role+" ["+join(a,',')+"]. Specify a config explicitly with --config_files.");
 check(!required||!a.empty(),"No "+role+" found. Supply it in a config.");
 return a.empty()?"":a[0];
}
string discover(string dir,string role,string sharedLD,string sharedQC,bool fast){
 fs::path d=fs::absolute(dir).lexically_normal();
 if(d.filename().empty())d=d.parent_path();
 check(fs::is_directory(d),"Expected a population directory: "+dir);
 string pop=d.filename().string();if(upper(pop).rfind("POP_",0)==0)pop=pop.substr(4);
 auto parent=d.parent_path();
 SS configs,train,valid,prefixes,ss,sets,ld,qc;
 for(auto&e:fs::directory_iterator(d))if(e.is_regular_file()&&e.path().extension()==".config")configs.push_back(e.path().string());
 if(!configs.empty()){
  string config=oneCandidate(configs,"config in "+dir);note("USING_CONFIG="+config);return config;
 }
 for(auto&base:{d,d/"genotypes",d/"genotype",d/"phenotypes",d/"phenotype",d/"sumstats",d/"gwas",d/"summary_statistics"}){
  if(!fs::is_directory(base))continue;
  for(auto&e:fs::directory_iterator(base)){
   if(!e.is_regular_file())continue;
   string path=e.path().string(),name=e.path().filename().string(),u=upper(name);
   if(u.empty()||u[0]=='.')continue;
   if(u=="QC_SNPLIST.TXT"||u=="SNP_FILE.TXT"||u=="QC_SNPS.TXT"){qc.push_back(path);continue;}
   if(u.size()>=5&&u.substr(u.size()-4)==".BED"){
    size_t end=u.size()-4,k=end;
    while(k>0&&isdigit(u[k-1]))--k;
    auto chr=u.substr(k,end-k);
    if(chr.size()&&chr.size()<=2&&stoi(chr)>=1&&stoi(chr)<=22&&chr.front()!='0')
     prefixes.push_back(path.substr(0,path.size()-name.size()+k));
    continue;
   }
   if(e.path().extension()==".bed"||e.path().extension()==".bim"||e.path().extension()==".fam"||e.path().extension()==".config")continue;
   bool gwas=base==d/"sumstats"||base==d/"gwas"||base==d/"summary_statistics"||u.find("GWAS")!=string::npos||u.find("SUMSTAT")!=string::npos||u.find(".GLM.")!=string::npos;
   if(gwas){ss.push_back(path);continue;}
   if(u.find("VALID")!=string::npos||u.find("HOLDOUT")!=string::npos)valid.push_back(path);
   else if(u.find("TUN")!=string::npos||u.find("TRAIN")!=string::npos||u.find("TEST")!=string::npos)train.push_back(path);
  }
 }
 check(!pop.empty()&&pop.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==string::npos,"Use a population folder named pop_NAME or NAME, or provide a config");
 string out=root+"/configs/"+role+"_"+pop+".config";
 fs::create_directories(root+"/configs");
 map<string,string> a={{"POP",pop},{"LDPOP",pop}};
 a["GENOTYPE_PREFIX"]=oneCandidate(prefixes,"genotype prefix");
 a["TUNING_PHENOTYPES"]=oneCandidate(train,"tuning file");
 a["VALIDATION_PHENOTYPES"]=oneCandidate(valid,"validation file");
 if(!ss.empty()){
  for(auto&folder:{d,parent}){
   for(string sub:{"1000G_sample","ld","LD","reference","ld_panel"})if(fs::is_directory(folder/sub))ld.push_back((folder/sub).string());
   if(fs::is_regular_file(folder/"qc_snplist.txt"))qc.push_back((folder/"qc_snplist.txt").string());
  }
  a["LD_PATH"]=sharedLD.empty()?oneCandidate(ld,"LD directory"):sharedLD;
  if(!a["LD_PATH"].empty()&&!fs::exists(fs::path(a["LD_PATH"])/(pop+"_IDs.txt"))&&fs::exists(fs::path(a["LD_PATH"])/(upper(pop)+"_IDs.txt")))a["LDPOP"]=upper(pop);
  a["SNP_FILE"]=sharedQC.empty()?oneCandidate(qc,"QC list"):sharedQC;
  // Prefer the exact POP.chr series when an alternate POP_half.chr example is present.
  SS exact;
  for(auto&f:ss){
   string name=fs::path(f).filename().string();
   for(size_t k=0;k<name.size();k++){
    if(!isdigit(name[k])||(k&&isdigit(name[k-1])))continue;
    auto end=name.find_first_not_of("0123456789",k);if(end==string::npos)end=name.size();
    auto ch=name.substr(k,end-k);
    if(ch.size()>2||ch[0]=='0'||stoi(ch)>22)continue;
    string prefix=f.substr(0,f.size()-name.size()+k),suffix=name.substr(end);
    bool another=false;
    for(int z=1;z<=22;z++)if(z!=stoi(ch)&&fs::is_regular_file(prefix+to_string(z)+suffix)){another=true;break;}
    if(!another)continue;
    sets.push_back(prefix+"\t"+suffix);
    if(upper(name.substr(0,k))==upper(pop+".chr"))exact.push_back(sets.back());
   }
  }
  if(ss.size()==1)a["SUMSTATS_FILE"]=ss[0];
  else{
   if(!exact.empty()&&sets.size()>exact.size()){
    for(auto&item:sets)if(find(exact.begin(),exact.end(),item)==exact.end())
     check(upper(fs::path(item.substr(0,item.find('\t'))).filename().string())==upper(pop+"_half.chr"),"Multiple GWAS series. Specify a config.");
    note("DISCOVERY="+pop+" selected "+pop+".chr (excluded "+pop+"_half.chr example)");
    sets=exact;
   }
   auto s=oneCandidate(sets,"chromosome series for "+pop,true);
   a["SUMSTATS_PREFIX"]=s.substr(0,s.find('\t'));a["SUMSTATS_SUFFIX"]=s.substr(s.find('\t')+1);
  }
 }
 auto emit=[&](){
  ofstream f(out);check(bool(f),"Cannot write "+out);
  f<<"# BridgePRS setup for "<<role<<". Check paths, sample size and allele coding before fitting.\n";
  for(string k:{"POP","LDPOP","LD_PATH","SNP_FILE","SUMSTATS_FILE","SUMSTATS_PREFIX","SUMSTATS_SUFFIX","SUMSTATS_SIZE","GENOTYPE_PREFIX","TUNING_PHENOTYPES","VALIDATION_PHENOTYPES"}){
   if(!a.count(k)||a.at(k).empty()){
    if(k=="SUMSTATS_SUFFIX"&&a.count("SUMSTATS_PREFIX"))f<<k<<"=\n";
    else if(k!="SUMSTATS_FILE"&&k!="SUMSTATS_PREFIX"&&k!="SUMSTATS_SUFFIX")f<<"# "<<k<<"=\n";
   }else f<<k<<"="<<a.at(k)<<"\n";
  }
  f<<"\n# Optional exact header overrides\n# SSF-P=the_pvalue\n# SSF-SE=stderr\n# SSF-FREQ=EAF\n";
  f.close();check(bool(f),"Cannot finish "+out);
 };
 emit();note("GENERATED_CONFIG="+out);
 if(!ss.empty()){
  Pop p(out,true);auto m=readGWAS(p,role,"",true);
  check(m.ix.count("N"),"No GWAS sample size column. Set SUMSTATS_SIZE in "+out+" and rerun setup with --config_files.");
  string n;
  for(int j=1;j<=(a.count("SUMSTATS_FILE")?1:22);j++){
   string file=a.count("SUMSTATS_FILE")?p.ss:p.ss+to_string(j)+p.suffix;
   if(!fs::exists(file)||fs::file_size(file)==0)continue;
   InputLine in(file);string s;
   while(in.next(s))if(!trim(s).empty()&&s.rfind("##",0)!=0)break;
   if(s.empty())continue;
   check(tokens(s,m.sep)==m.h,"Inconsistent headers in "+in.path);
   int read=0;
   while((!fast||read<128)&&in.next(s)){
    if(s.empty())continue;
    auto r=tokens(s,m.sep);check(r.size()==m.h.size(),"Field count in "+in.path);
    string x=r.at(m.ix.at("N"));if(n.empty())n=x;
    check(x==n,"Varying GWAS sample sizes. Review "+out+" and specify a suitable common-N input.");read++;
   }
  }
  check(!n.empty(),"No GWAS samples in "+p.ss);a["SUMSTATS_SIZE"]=n;emit();note("INFERRED_SUMSTATS_SIZE="+n+(fast?" (sampled)":" (all rows)"));
 }
 return out;
}
