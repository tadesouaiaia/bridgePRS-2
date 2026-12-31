// Included in pipeline.cpp's private namespace. Resolve stage overrides only
// after we know whether this is a build, a saved-model run or a full run.
struct StatisticalOptions {
 string global,base,target,estimator;
 bool cross=false;
 set<int> consumed;
 bool cs()const{return estimator=="cs";}
 StatisticalOptions(int n,char**v){
  for(int i=1;i<n;i++){
   string k=v[i];
   if(k=="--crossCorrs"){
    check(!cross,"Specify --crossCorrs once");cross=true;consumed.insert(i);continue;
   }
   if(k!="--estimator"&&k!="--tuneData"&&k!="--baseTuneData"&&k!="--targetTuneData")continue;
   auto& dest=k=="--estimator"?estimator:k=="--tuneData"?global:k=="--baseTuneData"?base:target;
   check(dest.empty(),"Duplicate option "+k);
   check(i+1<n,"Missing value for "+k);
   consumed.insert(i);consumed.insert(++i);dest=v[i];
   if(k=="--estimator")check(dest=="rr"||dest=="cs","Use --estimator rr or cs.");
   else check(dest=="auto"||dest=="indiv"||dest=="sumstats"||
              dest=="indiv,sumstats"||dest=="sumstats,indiv",
              k+" expects auto, indiv or sumstats. To compare both RR choices use indiv,sumstats.");
  }
 }
 static SS tuning(const string& value){
  if(value.empty())return {"auto"};
  SS result=split(value,',');
  for(auto& s:result)if(s=="indiv")s="individual";
  return result;
 }
 void resolve(const string&op,bool reuse,size_t count,SS&bs,SS&ts,bool port)const{
  const bool build=op=="base",single=!count&&!build;
  check(!build||(!cross&&estimator.empty()&&!port),
        "Base preparation is independent of target estimation. Omit --estimator, --crossCorrs and --port.");
  check(!single||!cross,"Configuration error: --crossCorrs requires at least two GWAS. Remove --crossCorrs or supply a base GWAS.");
  check(base.empty()||(!single&&!reuse&&op=="go"),"--baseTuneData applies only to go/full with raw bases. Use --tuneData for a separate stage.");
  check(target.empty()||op=="go"||op=="single","--targetTuneData applies to go/full. Use --tuneData for a separate stage.");
  bs=single||reuse?SS{"auto"}:tuning(base.empty()?global:base);
  ts=build?SS{"auto"}:tuning(target.empty()?global:target);
  if(port){
   check(!single,"Direct port requires a base.");
   check(!cross&&estimator.empty()&&target.empty()&&(!reuse||ts==SS{"auto"}),
         "Direct port applies frozen weights. Omit target tuning, --estimator and --crossCorrs.");
   ts={"port"};
  }
  if(cs()){
   check(bs.size()==1&&ts.size()==1,"CS accepts a single tuning data choice per stage.");
   check(ts.front()!="individual",
     "Individual-level CS target tuning is unsupported. Use --tuneData sumstats or --estimator rr. Validation data only evaluate scores.");
   ts={"sumstats"};
  }
 }
};
