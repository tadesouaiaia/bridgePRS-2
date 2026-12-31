void required(string file){
 check(fs::is_regular_file(file)&&bool(ifstream(file,ios::binary))&&fs::file_size(file)>0,"Missing, empty or unreadable file "+file);
}
size_t maxVariants=0,maxStudy=0;
set<string> verifyPanel(string prefix,bool study,string ldids="",string qc="",string* summary=nullptr){
 set<string> ref,keep,selected;size_t variants=0,overlap=0,checked=0;
 if(!study){
  for(auto&r:Table(ldids,false).rows)check(r.size()>=2&&selected.insert(r[1]).second,"Expected two columns and unique IIDs in "+ldids);
  for(auto&r:Table(qc,false).rows)keep.insert(r.at(0));
  check(!keep.empty()&&!selected.empty(),"LD IDs and SNP list must be nonempty");
 }
 for(int c=1;c<=22;c++){
  string stem=prefix+to_string(c);
  if(!fs::exists(stem+".bed")&&!fs::exists(stem+".fam")&&!fs::exists(stem+".bim")){
   excludeChr(c,"absent panel "+stem);continue;
  }
  if(fs::is_regular_file(stem+".bim")&&fs::file_size(stem+".bim")==0){
   excludeChr(c,"empty marker file "+stem);continue;
  }
  for(string s:{".bim",".fam",".bed"})required(stem+s);
  set<string> ids;InputLine fam(stem+".fam");string s;
  while(fam.next(s)){auto r=fields(s);check(r.size()>=6&&ids.insert(r[1]).second,"Bad FAM row or duplicate IID in "+fam.path);}
  check(!ids.empty(),"Empty FAM "+fam.path);
  if(ref.empty())ref=ids;
  else check(ref==ids,"Inconsistent chromosome IID sets in "+fam.path);
  size_t count=0,hits=0;InputLine bim(stem+".bim");
  while(bim.next(s)){
   auto r=fields(s);check(r.size()>=6&&r[0]==to_string(c),"Malformed or wrong-chromosome BIM row in "+bim.path);
   if(!study&&keep.count(r[1]))hits++;
   if((study||keep.count(r[1]))&&sampleIDs[c].count(r[1]))overlap++;
   count++;
  }
  if(!count||(!study&&!hits))excludeChr(c,"zero QC markers in "+bim.path);
  checked+=sampleIDs[c].size();variants+=count;
  ifstream bed(stem+".bed",ios::binary);unsigned char magic[3];bed.read((char*)magic,3);
  check(bed&&magic[0]==108&&magic[1]==27&&magic[2]==1,"Expected SNP-major PLINK BED in "+stem+".bed");
  check(fs::file_size(stem+".bed")==3+count*((ids.size()+3)/4),"BED length disagrees with BIM/FAM counts for "+stem);
 }
 if(!study){
  for(auto&id:selected)check(ref.count(id),"LD ID absent from panel. Check "+ldids+" against "+prefix+"1.fam");
  check(selected.size()>=10,"Too few LD samples in "+ldids);
 }else maxStudy=max(maxStudy,ref.size());
 if(checked){
  note("  GWAS_ID_MATCHES_IN_"+string(study?"GENOTYPES":"LD_AND_QC")+"="+to_string(overlap)+" of "+to_string(checked)+" sampled");
  if(!overlap)note("WARNING no sampled GWAS IDs match. Verify marker IDs and build before fitting.");
 }
 if(summary)*summary=to_string(study?ref.size():selected.size())+" people, "+to_string(variants)+" SNPs";
 maxVariants=max(maxVariants,variants);
 note(string("  ")+(study?"STUDY":"LD")+"  PANEL_VARIANTS="+to_string(variants)+"  SAMPLES="+to_string(study?ref.size():selected.size())+"  BED/BIM/FAM=checked");
 return ref;
}
long long capacity=1;
string gib(uintmax_t bytes){ostringstream s;s<<fixed<<setprecision(2)<<bytes/1073741824.;return s.str();}
void resources(){
 capacity=max(1u,std::thread::hardware_concurrency());
#ifdef __linux__
 cpu_set_t mask;CPU_ZERO(&mask);
 if(!sched_getaffinity(0,sizeof(mask),&mask))capacity=CPU_COUNT(&mask);
 long long quota,period;
 if(ifstream("/sys/fs/cgroup/cpu.max")>>quota>>period&&quota>0&&period>0)capacity=min(capacity,max(1LL,(quota+period-1)/period));
#endif
#if defined(_WIN32)
 string platform="Windows";
#elif defined(__APPLE__)
 string platform="macOS";
#elif defined(__linux__)
 string platform="Linux";
#else
 string platform="Unix";
#endif
 note("CPU_AVAILABLE_LOGICAL="+to_string(capacity)+"  CORES_REQUESTED="+cores);
 if(stoi(cores)>capacity)note("WARNING requested more threads than available. Consider --cores "+to_string(capacity));
 long long ram=0,limit,used;ifstream mem("/proc/meminfo");string key;
 while(getline(mem,key))if(key.rfind("MemAvailable:",0)==0)ram=stoll(key.substr(13))*1024;
 if(ifstream("/sys/fs/cgroup/memory.max")>>limit&&ifstream("/sys/fs/cgroup/memory.current")>>used&&limit>used)
  ram=ram?min(ram,limit-used):limit-used;
 auto free=fs::space(root).available;
 ui.line("Checking Requirements: "+platform+"  Cores: "+cores+"/"+to_string(capacity)+(ram?"  RAM free: "+gib(ram)+" GiB":"")+"  Disk free: "+gib(free)+" GiB");
 note("RAM_AVAILABLE_GiB="+(ram?gib(ram):"unknown")+"  OUTPUT_FREE_GiB="+gib(free));
#ifndef _WIN32
 struct statvfs sv;
 if(!statvfs(root.c_str(),&sv)&&sv.f_files){
  note("OUTPUT_FREE_INODES="+to_string(sv.f_favail));
  if(sv.f_favail<10000)note("WARNING few free files on output volume. Check df -i or choose another volume.");
 }
#endif
 if(free<1073741824ULL|| (ram&&ram<1073741824LL))note("WARNING less than 1 GiB of available RAM or disk. Check resources before fitting.");
}
void estimate(const vector<Choice>&choices,size_t bases,int folds,bool reuse,string previous){
 double seconds=0;
 bool comparable=bases==1&&!reuse&&folds==5&&maxVariants>=10000&&maxVariants<=40000&&maxStudy<=4000;
 for(auto&c:choices){
  if(c.target=="none"||c.target=="port")comparable=false;
  if(c.base=="individual")seconds+=c.target=="individual"?(binary=="1"?26:18):19;
  else seconds+=36;
 }
 string basis="example timing, 4 threads, about 20k variants, rough planning range";
 if(!previous.empty()){
  string log=previous+"/logs/run.log";required(log);map<string,string> vals;
  auto readMeta=[&](string path){
   ifstream input(path);string line;
   while(getline(input,line)){
    auto i=line.find('=');
    if(i==string::npos)continue;
    auto key=line.substr(0,i);
    if(key=="STATUS"||key=="END_UNIX"||key=="START_UNIX"||key=="BASE_METHOD"||key=="TARGET_METHOD"||key=="CORES")vals[key]=line.substr(i+1);
   }
  };
  readMeta(log);if(!vals.count("START_UNIX"))readMeta(previous+"/logs/steps.log");
  check(vals["STATUS"]=="SUCCESS"&&vals.count("END_UNIX")&&vals.count("START_UNIX")&&vals.count("BASE_METHOD")&&choices.size()==1&&vals["BASE_METHOD"]==choices[0].base&&vals["TARGET_METHOD"]==choices[0].target,"--estimate-from requires a completed single run with matching methods");
  seconds=max(1.,num(vals["END_UNIX"])-num(vals["START_UNIX"]));basis="previous run "+previous+" ("+vals["CORES"]+" threads), assumes comparable data and hardware";comparable=true;
 }
 if(!comparable){note("RUNTIME_ESTIMATE=unavailable for this workload. Use --estimate-from with a comparable completed run.");return;}
 double factor=max(1.,4./min(capacity,stoll(cores)));
 if(!previous.empty())factor=1;
 note("RUNTIME_SECONDS_APPROX="+to_string(long(max(1.,seconds*.5)))+".."+to_string(long(ceil(seconds*factor*2)))+"  BASIS="+basis);
}
