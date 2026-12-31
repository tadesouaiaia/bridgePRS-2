// Discovery GWAS reader. Only selected columns enter the numerical programs.
#include "gwas_header.hpp"
void note(string s){
 if(report.is_open())report<<s<<endl;
 if(s.rfind("WARNING",0)==0){ui.field("Warning",s.substr(8));return;}
 static const map<string,string> visible={
  {"BASE_MODEL","Base model"},{"GENERATED_CONFIG","New config"},{"NORMALIZED","GWAS folder"},
  {"RUN_COMMAND","Run command"},{"DIAGNOSTICS","Diagnostics"},{"WEIGHTS","SNP weights"},
  {"USING_CONFIG","Config"},{"RUNTIME_ESTIMATE","Time estimate"},{"RUNTIME_SECONDS_APPROX","Estimated sec"},
  {"INFERRED_SUMSTATS_SIZE","Inferred GWAS N"},{"DISCOVERY","GWAS files"},{"JOINT_BASE","Base input"},
  {"EFFECT_CORR","Transfer model"}};
 auto i=s.find('=');
 auto found=visible.find(s.substr(0,i));
 if(i!=string::npos&&found!=visible.end())ui.field(found->second,s.substr(i+1));
}
const vector<pair<string,string>> schema={{"SNPID","ID"},{"REF","REF"},{"ALT","A1"},{"BETA","BETA"},{"P","P"},{"SE","SE"},{"FREQ","A1_FREQ"},{"N","OBS_CT"},{"POS","POS"}};
struct Mapping {
 map<string,int> ix;SS h;char sep=0;string scale;
 string column(string k)const{return ix.count(k)?h[ix.at(k)]:"";}
 void resolve(const Pop&p,string line,bool single,string file){
  sep=line.find('\t')!=string::npos?'\t':line.find(',')!=string::npos?',':line.find(';')!=string::npos?';':0;
  h=tokens(line,sep);set<string> unique;set<int> used;
  for(auto&s:h)check(!s.empty()&&unique.insert(s).second,"Blank or repeated header '"+s+"'");
  for(auto&[key,options]:aliases){
   string pin=p.get("SSF-"+key);SS hits;int q=-1;
   for(int j=0;j<int(h.size());j++){
    if(pin.empty()?find(options.begin(),options.end(),norm(h[j]))!=options.end():h[j]==pin){hits.push_back(h[j]);q=j;}
   }
   if(hits.empty()&&key=="ALT"&&pin.empty())for(int j=0;j<int(h.size());j++)if(norm(h[j])=="ALT"){hits.push_back(h[j]);q=j;}
   check(hits.size()<2,"Ambiguous "+key+" columns ["+join(hits,'/')+"]. Choose one in this population's config, e.g. SSF-"+key+"="+(hits.empty()?"":hits.front()));
   if(q<0){
    check(pin.empty(),"Configured SSF-"+key+"="+pin+" does not exist");
    check(key!="SNPID"&&key!="ALT"&&key!="REF"&&key!="P"&&key!="BETA"&&!(key=="CHR"&&single),"Missing "+key+". Set SSF-"+key+"=<header> in this population's config");
   }else{check(used.insert(q).second,"Column mapped twice: "+h[q]);ix[key]=q;}
  }
  string b=norm(column("BETA")),name=upper(file);
  bool logistic=b=="LOGITBETA"||b=="LNBETAOR"||name.find(".GLM.LOGISTIC")!=string::npos||b=="LOGOR"||b=="LOGODDS"||b=="LOGODDSRATIO"||b=="LNOR"||b=="LOGISTICBETA"||norm(column("SE"))=="SELOGOR"||norm(column("SE"))=="LOGORSE"||any_of(h.begin(),h.end(),[](string s){return norm(s)=="ZSTATLOGISTIC";});
  scale=(b=="OR"||b=="ODDSRATIO")?"OR":logistic?"LOGISTIC":(b=="LINEARBETA"||name.find(".GLM.LINEAR")!=string::npos?"LINEAR (header or filename)":"LINEAR (assumed from beta, verify scale)");
  string declared=norm(p.get("EFFECT_TYPE"));
  if(declared=="LOGOR"||declared=="LOGODDS")declared="LOGISTIC";
  if(declared=="ODDSRATIO")declared="OR";
  check(declared.empty()||declared=="LINEAR"||declared=="LOGISTIC"||declared=="OR","Unknown EFFECT_TYPE");
  if(!declared.empty()){
   bool explicitLog=logistic&&b!="OR"&&b!="ODDSRATIO"&&
     (b=="LOGOR"||b=="LNOR"||b=="LOGODDS"||b=="LOGISTICBETA"||b=="LOGODDSRATIO"||b=="LOGITBETA"||b=="LNBETAOR");
   check(!(scale=="OR"&&declared!="OR")&&!(explicitLog&&declared!="LOGISTIC")&&
         !(logistic&&declared=="LINEAR")&&!(b=="LINEARBETA"&&declared!="LINEAR"),"Contradictory EFFECT_TYPE and GWAS header");
  }
  if(!declared.empty()&&declared!="LINEAR")scale=declared+" (declared)";
  else if(declared=="LINEAR"&&scale.rfind("LINEAR",0)==0)scale="LINEAR (declared)";
 }
};
void excludeChr(int c,string why){
 mask.at(c-1)='0';note("WARNING SKIP_CHR="+to_string(c)+"  REASON="+why);
}
void applyMask(){
 check(mask.find('1')!=string::npos,"No usable autosomes in the selected population");
 host::environment("BRIDGE_AUTOSOME_MASK",mask.c_str());
 SS used;for(int c:chromosomes())used.push_back(to_string(c));
 note("ACTIVE_CHROMOSOMES="+join(used));
}
void inferSuffix(Pop&p){
 if(p.get("SUMSTATS_FILE")!=""||p.cfg.count("SUMSTATS_SUFFIX"))return;
 auto pre=fs::path(p.ss);string start=pre.filename().string();SS options;
 set<string> candidates;
 for(auto&e:fs::directory_iterator(pre.parent_path())){
  string n=e.path().filename().string();if(n.rfind(start,0)!=0)continue;
  size_t k=n.find_first_not_of("0123456789",start.size());if(k==string::npos)k=n.size();
  string ch=n.substr(start.size(),k-start.size());if(ch.empty()||ch.size()>2||stoi(ch)<1||stoi(ch)>22)continue;
  candidates.insert(n.substr(k));
 }
 options.assign(candidates.begin(),candidates.end());
 check(options.size()==1,"Cannot infer one chromosome suffix for "+p.ss+". Set SUMSTATS_SUFFIX in config");p.suffix=options[0];
}
bool quick=false;
struct BinaryGWAS {
 bool active=false, odds=false, rawSE=false;
 double cases=0, controls=0, factor=0;
 void configure(const Mapping&m,const Pop&p){
  active=m.scale.rfind("LINEAR",0)!=0;
  odds=m.scale.rfind("OR",0)==0;
  string h=norm(m.column("SE")),se=norm(p.get("SE_SCALE"));
  check(se.empty()||se=="OR"||se=="LOGOR","Use SE_SCALE=OR or LOGOR");
  rawSE=h=="SEOR"||h=="ORSE"||se=="OR";
  check(!rawSE||odds,"SE on OR scale requires OR input");
  check(!(rawSE&&(se=="LOGOR"||h=="SELOGOR"||h=="LOGORSE")),"Conflicting SE scale");
  if(!active)return;
  check(m.ix.count("SE"),"Logistic GWAS requires SE of log odds or explicitly labelled SE_OR");
  check((m.ix.count("CASES")||!p.get("N_CASES").empty())&&(m.ix.count("CONTROLS")||!p.get("N_CONTROLS").empty()),
        "Logistic GWAS requires discovery N_CASES and N_CONTROLS in config or columns");
  note(string("  BINARY_GWAS=first-order standardized observed scale  SE_SCALE=")+(rawSE?"OR (delta method)":"LOGOR")+"  CASES="+m.column("CASES")+"  CONTROLS="+m.column("CONTROLS"));
 }
 void transform(const Pop&p,const Mapping&m,const SS&r,const SS&keys,SS&row){
  if(!active)return;
  auto count=[&](string key){
   string cfg=p.get("N_"+key);double n=num(m.ix.count(key)?r.at(m.ix.at(key)):cfg);
   check(isfinite(n)&&n>0&&floor(n)==n&&(cfg.empty()||num(cfg)==n),"Invalid or inconsistent N_"+key);return n;
  };
  double a=count("CASES"),b=count("CONTROLS"),n=a+b;
  check(n==num(p.N)&&(!m.ix.count("N")||n==num(r.at(m.ix.at("N")))),"Discovery case and control counts must sum to SUMSTATS_SIZE and row N");
  if(!factor){
   cases=a;controls=b;factor=sqrt((a/n)*(b/n));
   note("  DISCOVERY_CASES="+fmt(a)+"  DISCOVERY_CONTROLS="+fmt(b)+"  N_EFFECTIVE="+fmt(4*a*b/n)+"  BETA_MULTIPLIER="+fmt(factor));
  }
  check(a==cases&&b==controls,"Changing case/control counts require a constant-sample GWAS");
  size_t bi=find(keys.begin(),keys.end(),"BETA")-keys.begin(),si=find(keys.begin(),keys.end(),"SE")-keys.begin();
  double x=num(row[bi]),se=num(row[si]);
  if(odds){check(x>0,"Odds ratio must be strictly positive");if(rawSE)se/=x;x=log(x);}
  check(isfinite(se*factor)&&se*factor>0&&isfinite(x*factor),"Invalid transformed beta or SE");
  row[bi]=fmt(x*factor);row[si]=fmt(se*factor);row.push_back(row[si]);
 }
};
map<int,set<string>> sampleIDs;
Mapping readGWAS(Pop&p,string role,string out,bool inspect=false){
 sampleIDs.clear();inferSuffix(p);bool single=!p.get("SUMSTATS_FILE").empty();Mapping m;
 if(!inspect)ui.startLine(ui.label("Sumstats")+"Checking "+ui.path(p.ss)+(single?"":"{chr}"+p.suffix));
 double low=INFINITY,high=-INFINITY;
 note(role+"  POP="+p.pop+"  SUMSTATS="+p.ss+(single?"":"{1..22}"+p.suffix));
 vector<unique_ptr<Writer>> writers(23);vector<size_t> count(23);
 string head;SS keys;BinaryGWAS binaryGWAS;
 unordered_set<string> variantIDs;
 for(int c=1;c<=(single?1:22);c++){
  string path=single?p.ss:p.ss+to_string(c)+p.suffix;
  if(!single&&(!fs::exists(path)||(fs::is_regular_file(path)&&!fs::file_size(path))))continue;
  InputLine in(path);string line;
  try{
   while(in.next(line))if(!trim(line).empty()&&line.rfind("##",0)!=0)break;
   if(trim(line).empty()||line.rfind("##",0)==0)continue;
   if(head.empty()){
    head=line;m.resolve(p,line,single,path);
    note("  DELIMITER="+string(m.sep=='\t'?"tab":m.sep==','?"comma":m.sep==';'?"semicolon":"whitespace")+"  EFFECT="+m.scale);
    SS labels,cols;
    for(auto&[k,col]:schema){
     string h=m.column(k);labels.push_back(k+"="+(h.empty()?"absent":h)+(p.get("SSF-"+k).empty()?"":" [config]"));
     if(!h.empty()){keys.push_back(k);cols.push_back(col);}
    }
    note("  "+join(labels,' ')+" CHR="+(m.column("CHR").empty()?"file":m.column("CHR")));

    if(inspect)return m;
    binaryGWAS.configure(m,p);if(binaryGWAS.active)cols.push_back("SPLIT_SE");
    if(!out.empty()){
     ensure_output_parent(out);
     for(int j=1;j<=22;j++){writers[j]=make_unique<Writer>(out+to_string(j)+".tsv.gz");writers[j]->line(join(cols,'\t'));}
    }
   }else check(line==head,"Header or delimiter differs from first available chromosome");
   size_t sampled=0;
   while((!quick||sampled<(single?512:128))&&in.next(line)){
    if(line.empty())continue;
    sampled++;auto r=tokens(line,m.sep);check(r.size()==m.h.size(),"Unexpected field count");
    int j=c;
    if(m.ix.count("CHR")){
     auto chr=upper(r.at(m.ix.at("CHR")));if(chr.rfind("CHR",0)==0)chr.erase(0,3);
     check(!chr.empty()&&chr.find_first_not_of("0123456789")==string::npos,"Expected autosome 1..22, found "+chr);
     j=stoi(chr);check(j>=1&&j<=22&&(single||j==c),"Chromosome mismatch");
    }
    SS row;
    for(auto&k:keys){
     string value=r.at(m.ix.at(k));check(!value.empty()&&value.find_first_of(" \t,")==string::npos,"Invalid "+k+" field");
     if(k=="SNPID"||k=="ALT"||k=="REF")check(value!="."&&value!="NA","Missing "+k);
     else{
      double v=num(value);check(isfinite(v),"Nonfinite "+k);
      if(k=="BETA"){low=min(low,v);high=max(high,v);}
      if(k=="P"||k=="FREQ")check(v>=0&&v<=1,"Invalid "+k);
      if(k=="SE"||k=="N"||k=="POS")check(v>0,"Invalid "+k);
     }
     row.push_back(value);
    }
    check(variantIDs.insert(row.at(0)).second,"Duplicate SNP identifier "+row.at(0));
    binaryGWAS.transform(p,m,r,keys,row);
    if(upper(row.at(1))==upper(row.at(2))){
     auto other=find_if(m.h.begin(),m.h.end(),[](string s){return norm(s)=="ALT";});
     if(norm(m.column("ALT"))=="A1"&&norm(m.column("REF"))=="REF"&&other!=m.h.end()&&p.get("SSF-REF").empty())
      row[1]=r[other-m.h.begin()];
     check(upper(row[1])!=upper(row[2]),"Same effect and other allele at "+row[0]+". Check SSF-ALT and SSF-REF");
    }
    if(count[j]<512)sampleIDs[j].insert(row[0]);
    if(writers[j])writers[j]->line(join(row,'\t'));count[j]++;
   }
   ui.tick();
  }catch(exception&e){throw runtime_error("ParseError "+role+" "+path+" line "+to_string(in.line)+": "+e.what());}
 }
 size_t total=0;for(int j=1;j<=22;j++){if(!(single&&quick)&&!count[j])excludeChr(j,role+" missing or empty GWAS");total+=count[j];}
 if(quick&&single)note("  Single GWAS file sampled. Run --full-check to verify chromosome coverage.");
 check(total>0,"No GWAS rows in "+p.ss);
 effectiveN[p.pop]=binaryGWAS.active?fmt(4*binaryGWAS.cases*binaryGWAS.controls/num(p.N)):p.N;
 note(string(quick?"  GWAS_ROWS_SAMPLED=":"  GWAS_ROWS=")+to_string(total)+(single&&quick?"  CHROMOSOMES=not fully scanned":"  GWAS_CHROMOSOMES="+to_string(count_if(count.begin(),count.end(),[](size_t n){return n>0;}))+"")+"  GWAS_N="+p.N);
 if(isfinite(low))note("  INPUT_EFFECT_RANGE="+fmt(low)+","+fmt(high));
 ui.complete();
 SS mapped;for(auto&key:keys)mapped.push_back(m.column(key));
 auto scale=m.scale.find("assumed")!=string::npos?"Linear (assumed)":m.scale.substr(0,m.scale.find(' '));
 ui.row("GWAS",{"N="+p.N,to_string(total)+(quick?" sampled":" rows"),scale,"Fields: "+join(mapped)});
 return m;
}
