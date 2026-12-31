// Concise terminal and run.log output. The worker transcript lives in steps.log.
#pragma once
struct RunReport {
 ofstream file;
 using Clock=chrono::steady_clock;
 Clock::time_point start,jobStart;
 string job;
 unsigned index=0;
 size_t used=0;
 vector<string> pending;
 static string wallTime(){
  auto t=time(nullptr);tm now{};
#ifdef _WIN32
  localtime_s(&now,&t);
#else
  localtime_r(&t,&now);
#endif
  ostringstream out;out<<put_time(&now,"%a %b %d %H:%M:%S %Y");return out.str();
 }
 static string seconds(Clock::time_point t){
  ostringstream s;double sec=chrono::duration<double>(Clock::now()-t).count();
  if(sec>=60){s<<int(sec/60)<<"m ";sec=fmod(sec,60.);}
  s<<fixed<<setprecision(2)<<sec<<"s";return s.str();
 }
 static string number(double value,int precision=4){
  ostringstream out;out<<setprecision(precision)<<value;return out.str();
 }
 static string argument(const string& a){
  if(!a.empty()&&a.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_/.:,=+\\")==string::npos)return a;
  ostringstream s;s<<quoted(a);return s.str();
 }
 static string path(string value){
  static const string here=fs::current_path().string()+char(fs::path::preferred_separator);
  if(value.rfind(here,0)==0)value.erase(0,here.size());
  return value;
 }
 void emit(const string& s,bool error=false){
  (error?cerr:cout)<<s<<flush;
  if(file.is_open())file<<s<<flush;
 }
 void line(const string& s){
  if(job.empty())emit(s+"\n");else pending.push_back(s);
 }
 static string label(const string& name){
  return string(name.size()<15?15-name.size():0,' ')+name+": ";
 }
 void row(string name,const vector<string>& parts){
  string prefix=label(name),text;
  for(auto& p:parts)if(!p.empty()){
   if(!text.empty()&&prefix.size()+text.size()+2+p.size()>108){
    line(prefix+text);prefix=string(prefix.size(),' ');text.clear();
   }
   if(!text.empty())text+="  ";
   text+=p;
  }
  if(!text.empty())line(prefix+text);
 }
 void field(string name,string value){row(name,{path(value)});}
 void title(string name){line(name+":");}
 void begin(string filename,string program,string command,int argc,char**argv){
  start=Clock::now();file.open(filename,ios::app);check(bool(file),"Cannot open "+filename);
  line("BridgePRS 2 Begins at "+wallTime()+"  (" BRIDGE_VERSION ")");
  string cmd=argument(program)+" "+command;
  for(int i=0;i<argc;i++)cmd+=" "+argument(argv[i]);
  line("Bridge Command-Line: "+cmd);
 }
 void stage(string name){
  index=0;field("Begin Module",name);
 }
 bool active()const{return !job.empty();}
 void startLine(const string& text){
  job=text;jobStart=Clock::now();used=text.size()+3;
  emit(text+"...");
 }
 void task(string name){
  startLine("     JOB"+to_string(++index)+": "+name);
 }
 void tick(){
  if(active()&&used<63){emit(".");++used;}
 }
 void finish(bool success){
  if(!active())return;
  emit(string(used<63?63-used:0,'.')+(success?"Complete":"Failed")+" "+seconds(jobStart)+"\n");
  job.clear();
  for(auto& s:pending)line(s);
  pending.clear();
 }
 void complete(){finish(true);}
 void done(const string& after=""){
  complete();
  row("Logs",{path(root)+"/logs/run.log","Debug: "+path(root)+"/logs/steps.log"});
#ifndef _WIN32
  rusage self{},children{};
  if(!getrusage(RUSAGE_SELF,&self)&&!getrusage(RUSAGE_CHILDREN,&children)){
   const auto cpu=[](const timeval&t){return t.tv_sec+1e-6*t.tv_usec;};
   const double total=cpu(self.ru_utime)+cpu(self.ru_stime)+cpu(children.ru_utime)+cpu(children.ru_stime);
   long peak=max(self.ru_maxrss,children.ru_maxrss);
#ifdef __APPLE__
   peak/=1024;
#endif
   report<<"CPU_SECONDS="<<total<<"\nMAX_PROCESS_RSS_KIB="<<peak<<"\nWALL="<<seconds(start)<<endl;
   row("Resources",{"CPU "+to_string(total)+"s","Max process RSS "+to_string(peak)+" KiB"});
  }
#endif
  field("Finished",wallTime()+"  Elapsed: "+seconds(start));
  if(!after.empty())line("\n"+after);
  file<<"STATUS=SUCCESS"<<endl;
 }
 void fail(string reason){
  if(!file.is_open())return;
  finish(false);
  emit(label("Error")+reason+"\n",true);
  emit(label("Debug log")+path(root)+"/logs/steps.log\n",true);
  file<<"STATUS=FAILED"<<endl;
 }
} ui;
